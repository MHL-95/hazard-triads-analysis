# ==============================================================================
# 39b_reciprocity_report.R
# Check the saved C and D graphs, then write the workbook, CSV files, figures and
# outputs/reciprocity/summary.md. No graphs are resampled.
# Run from the project root.
# ==============================================================================
local({
  suppressPackageStartupMessages({library(igraph);library(openxlsx)})
  source('R/39_reciprocity_validation.R',local=environment())
  regression<-reciprocity_regression_tests()
  local_reachability<-reciprocity_local_connectivity_tests()
  base<-'outputs/cache/reciprocity'
  production<-c(C=file.path(base,'production_b2000000_t50000_n2500'),D=file.path(base,'production_b2000000_t100000_n2500'))
  validation<-file.path(base,'validation_b5000000_t100000_n250')
  observed<-readRDS(file.path(base,'observed.rds'));g<-observed$g;A<-observed$A;dom<-observed$dom;domains<-observed$domains;ids<-V(g)$name;n<-vcount(g);nd<-length(domains);cls<-observed$classes
  observed_mutual<-which(A==1&t(A)==1&upper.tri(A),arr.ind=TRUE)
  mk<-observed_mutual[,1]+n*(observed_mutual[,2]-1L);mrk<-observed_mutual[,2]+n*(observed_mutual[,1]-1L)
  loadchains<-function(folder,model)lapply(1:4,function(i){
    p<-file.path(folder,paste0(model,'_chain',i,'.rds'));if(!file.exists(p))stop('Required validated chain missing: ',p);z<-readRDS(p)
    stopifnot(identical(unname(z$input_md5),unname(tools::md5sum(c('data/raw/nodes_0920.xlsx','data/raw/edges_0920.xlsx')))),identical(unname(z$kernel_md5),unname(tools::md5sum('R/39_reciprocity_kernel.cpp'))),identical(z$node_ids,ids))
    # Measure overlap against the same observed graph for every chain.
    z$initial_reference_overlap<-z$stats[,c('edge_overlap','mutual_overlap')]
    for(j in seq_along(z$graphs)){el<-z$graphs[[j]];k<-el[,1]+n*(el[,2]-1L);z$stats[j,'edge_overlap']<-sum(A[el]);z$stats[j,'mutual_overlap']<-sum(mk%in%k & mrk%in%k)}
    z
  })
  chains<-setNames(lapply(c('C','D'),function(m)loadchains(production[m],m)),c('C','D'))
  checks<-setNames(lapply(c('C','D'),function(m)loadchains(validation,m)),c('C','D'))
  outdir<-'outputs/tables';dir.create(outdir,showWarnings=FALSE,recursive=TRUE)
  reportdir<-'outputs/reciprocity';dir.create(reportdir,showWarnings=FALSE,recursive=TRUE)
  classes<-joint_tables<-props_tables<-prefix<-val_classes<-list()
  diagnostics<-stability<-move_rows<-bucket_rows<-turnover_rows<-gate_rows<-bench_rows<-support_rows<-role_rows<-audit_rows<-tail_rows<-mh_rows<-list()
  joint_grid<-expand.grid(sink=domains,relay=domains,source=domains,stringsAsFactors=FALSE)[c('source','relay','sink')]
  joint_grid$statistic<-do.call(paste,c(joint_grid,sep='->'));stopifnot(identical(joint_grid$statistic,observed$joint_names))
  refmix<-matrix(observed$ref_mix,8,8,byrow=TRUE,dimnames=list(domains,domains))
  eligible<-mapply(function(s,r,t)refmix[s,r]>0&&refmix[r,t]>0,joint_grid$source,joint_grid$relay,joint_grid$sink)
  stopifnot(sum(eligible)==288)
  pooled<-function(cc,element='stats')do.call(rbind,lapply(cc,`[[`,element))
  mdiag<-function(cc,element,columns){
    do.call(rbind,lapply(columns,function(stat){x<-sapply(cc,function(z)z[[element]][,stat]);data.frame(statistic=stat,t(reciprocity_mcmc(x)),nonzero_draws=sum(x!=0),mean=mean(x),sd=sd(as.vector(x)))}))
  }
  # Independent R implementation uses named domain strings, rather than the C++ index arithmetic.
  jointR<-function(el){B<-matrix(FALSE,n,n);B[el]<-TRUE;asym<-B&!t(B);counts<-setNames(integer(512),observed$joint_names)
    for(j in 1:n){ins<-which(asym[,j]);outs<-which(asym[j,]);if(!length(ins)||!length(outs))next
      pairs<-expand.grid(i=ins,k=outs);pairs<-pairs[pairs$i!=pairs$k & !B[cbind(pairs$i,pairs$k)] & !B[cbind(pairs$k,pairs$i)],,drop=FALSE]
      if(!nrow(pairs))next
      labels<-paste(V(g)$domain[pairs$i],V(g)$domain[j],V(g)$domain[pairs$k],sep='->');tt<-table(labels);counts[names(tt)]<-counts[names(tt)]+as.integer(tt)
    };counts}
  stopifnot(identical(as.integer(jointR(as_edgelist(g,names=FALSE))),as.integer(observed$obsjoint)))
  for(role in c('source','relay','sink')){
    expected<-switch(role,source=c(248L,717L,586L,253L,1749L,3144L,586L,1657L),relay=c(207L,360L,1386L,14L,1124L,1096L,205L,4548L),sink=c(702L,1292L,2310L,0L,949L,319L,155L,3213L))
    stopifnot(identical(as.integer(vapply(domains,function(d)sum(observed$obsjoint[joint_grid[[role]]==d]),integer(1))),expected))
  }
  # Independently check the recorded Metropolis-Hastings proposal paths.
  balance_audit<-function(a){
    bucket<-function(e)dom[e[,1]]*nd+dom[e[,2]]+1L
    oa<-a$old_asym;na<-a$new_asym;om<-a$old_mutual;nm<-a$new_mutual
    full<-function(aa,mm)rbind(aa,mm,mm[,2:1,drop=FALSE]);old<-full(oa,om);new<-full(na,nm)
    stopifnot(identical(tabulate(old[,1],n),tabulate(new[,1],n)),identical(tabulate(old[,2],n),tabulate(new[,2],n)),identical(tabulate(as.vector(om),n),tabulate(as.vector(nm),n)),identical(tabulate(bucket(old),64),tabulate(bucket(new),64)))
    before<-a$asym_bucket_counts_before;after<-before-tabulate(bucket(oa),64)+tabulate(bucket(na),64)
    logprob<-function(counts,b){s<-0;for(k in b){stopifnot(counts[k]>0);s<-s-log(counts[k]);counts[k]<-counts[k]-1L};s}
    f<-logprob(before,bucket(oa));r<-logprob(after,bucket(na));ratio<-r-f
    stopifnot(abs(ratio-a$log_q_reverse_over_forward)<1e-10,abs((f+min(0,ratio))-(r+min(0,-ratio)))<1e-10)
    # Reverse pairs restore exactly the selected old arc set (order 1,2,4,3).
    rev<-na[c(1,2,4,3),,drop=FALSE];rev[,2]<-rev[c(2,1,4,3),2]
    stopifnot(setequal(paste(rev[,1],rev[,2]),paste(oa[,1],oa[,2])))
    TRUE
  }
  set.seed(20250921)
  model_status<-setNames(character(2),c('C','D'))
  for(model in c('C','D')){
    cc<-chains[[model]];vv<-checks[[model]];mat<-pooled(cc);jm<-pooled(cc,'joint');vm<-pooled(vv)
    stopifnot(nrow(mat)==10000L,nrow(vm)==1000L,all(mat[,'wedges']==48963),all(rowSums(jm)==mat[,'021C']))
    for(ch in 1:4){
      stopifnot(identical(cc[[ch]]$node_ids,ids),identical(unname(cc[[ch]]$kernel_md5),unname(tools::md5sum('R/39_reciprocity_kernel.cpp'))))
      audits<-cc[[ch]]$diagnostics$targeted_audits;stopifnot(length(audits)>0,all(vapply(audits,balance_audit,logical(1))))
      for(i in sample(seq_len(cc[[ch]]$draws),5)){stopifnot(identical(as.integer(jointR(cc[[ch]]$graphs[[i]])),as.integer(cc[[ch]]$joint[i,])))}
      audit_rows[[length(audit_rows)+1L]]<-data.frame(model=model,chain=ch,independent_domain_graph_checks=5,targeted_detailed_balance_checks=length(audits),all_pass=TRUE)
    }
    classes[[model]]<-reciprocity_summary(observed$obs,mat[,cls],cls,4:16)
    for(j in seq_along(cls)){
      threshold<-abs(observed$obs[j]-classes[[model]]$null_mean[j]);mu<-classes[[model]]$null_mean[j]
      tx<-sapply(cc,function(z)as.integer(abs(z$stats[,cls[j]]-mu)>=threshold-1e-10));td<-reciprocity_mcmc(tx)
      # Binomial interval; it does not correct for dependence between draws.
      ci<-binom.test(sum(tx),length(tx))$conf.int
      tail_rows[[length(tail_rows)+1L]]<-data.frame(model=model,statistic=cls[j],exceedances=sum(tx),B=length(tx),tail_rhat=td['rhat'],tail_ess=td['ess_raw'],nominal_iid_lower=ci[1],nominal_iid_upper=ci[2],iid_interval_only=TRUE)
    }
    prefix[[model]]<-reciprocity_summary(observed$obs,do.call(rbind,lapply(cc,function(z)z$stats[1:250,cls])),cls,4:16)
    val_classes[[model]]<-reciprocity_summary(observed$obs,vm[,cls],cls,4:16)
    d<-mdiag(cc,'stats',colnames(mat));d$model<-model;d$kind<-'graph';diagnostics[[length(diagnostics)+1L]]<-d
    dj<-mdiag(cc,'joint',colnames(jm));dj$model<-model;dj$kind<-'joint';diagnostics[[length(diagnostics)+1L]]<-dj
    main<-d[d$statistic%in%c(cls,'connected','support','edge_overlap','mutual_overlap','node_domain_l1','mutual_mix_l1') & d$constant==0,]
    mixdiag<-d[grepl('^mutual_mix_[0-9]',d$statistic)&d$constant==0&d$nonzero_draws>=100,]
    common<-dj[dj$constant==0&dj$nonzero_draws>=100,]
    assessed<-rbind(main,mixdiag,common)
    acceptable<-all(is.finite(assessed$rhat)&assessed$rhat<1.01&assessed$ess_bulk>400)
    model_status[model]<-if(acceptable)'PASS' else 'FAIL'
    gate_rows[[model]]<-data.frame(model=model,saved_graphs=nrow(mat),independent_longer_spacing_graphs=nrow(vm),vertices=244,arcs=1857,mutual_dyads=74,reciprocity=148/1857,every_degree_vector_checked=TRUE,global_domain_matrix_checked=model=='D',max_assessed_rhat=max(assessed$rhat),min_assessed_bulk_ess=min(assessed$ess_bulk),max_primary_rhat=max(main$rhat),min_primary_bulk_ess=min(main$ess_bulk),assessed_summaries=nrow(assessed),sparse_joint_cells=sum(dj$constant==0&dj$nonzero_draws<100),constant_joint_cells=sum(dj$constant==1),status=model_status[model])
    vdiag<-mdiag(vv,'stats',c(cls,'connected','support'))
    stab<-merge(d[d$statistic%in%c(cls,'connected','support'),c('statistic','mean','sd','ess_raw')],vdiag[c('statistic','mean','sd','ess_raw')],by='statistic',suffixes=c('_production','_validation'))
    stab$mean_difference<-stab$mean_production-stab$mean_validation;stab$mc_se_difference<-sqrt(stab$sd_production^2/stab$ess_raw_production+stab$sd_validation^2/stab$ess_raw_validation);stab$standardized_difference<-stab$mean_difference/stab$mc_se_difference;stab$model<-model;stability[[model]]<-stab
    bench<-reciprocity_summary(40729,matrix(mat[,'connected'],ncol=1),'connected');bench$model<-model;bench$deficit_pct<-100*(1-bench$oe);bench$observed_W<-48963;bench$null_W_mean<-mean(mat[,'wedges']);bench$wedge_difference<-0;bench$observed_T<-4117;bench$null_T_mean<-mean(mat[,'triangles']);bench$minus_two_triangle_difference<--2*(4117-bench$null_T_mean);stopifnot(abs((40729-bench$null_mean)-bench$minus_two_triangle_difference)<1e-8);bench_rows[[model]]<-bench
    jt<-reciprocity_summary(observed$obsjoint,jm,observed$joint_names);jt<-cbind(joint_grid[c('source','relay','sink')],jt);jt$observed_pct<-100*observed$obsjoint/8940;jt$null_mean_count_share_pct<-100*jt$null_mean/mean(mat[,'021C']);jt$mixing_upperbound_eligible<-eligible;jt$q_bh_mixing_eligible<-NA_real_;if(model=='D')jt$q_bh_mixing_eligible[eligible]<-p.adjust(jt$p_empirical[eligible],'BH');joint_tables[[model]]<-jt
    proportions<-jm/rowSums(jm);pt<-reciprocity_summary(observed$obsjoint/8940,proportions,observed$joint_names);pt<-cbind(joint_grid[c('source','relay','sink')],pt);props_tables[[model]]<-pt
    # Distributional composition benchmark, distinct from total chain abundance.
    q<-colMeans(proportions);js<-function(p){mid<-(p+q)/2;terms<-numeric(length(p));i<-p>0;terms[i]<-terms[i]+.5*p[i]*log(p[i]/mid[i]);i<-q>0;terms[i]<-terms[i]+.5*q[i]*log(q[i]/mid[i]);sum(terms)}
    jsobs<-js(observed$obsjoint/8940);jsnull<-apply(proportions,1,js)
    sup<-reciprocity_summary(196,matrix(mat[,'support'],ncol=1),'realised_domain_support');sup$model<-model
    sup$composition_js_observed<-jsobs;sup$composition_js_null_mean<-mean(jsnull);sup$composition_js_p_upper<-(1+sum(jsnull>=jsobs))/(nrow(jm)+1);support_rows[[model]]<-sup
    for(role in c('source','relay','sink'))for(domain in domains){ix<-joint_grid[[role]]==domain;oc<-sum(observed$obsjoint[ix]);nc<-rowSums(jm[,ix,drop=FALSE]);rp<-reciprocity_summary(oc/8940,matrix(nc/rowSums(jm),ncol=1),paste(role,domain,sep=':'));rp$model<-model;rp$position<-role;rp$domain<-domain;rp$observed_count<-oc;role_rows[[length(role_rows)+1L]]<-rp}
    mh<-joint_grid$source=='MH'|joint_grid$relay=='MH'|joint_grid$sink=='MH';mh_tl<-mh&joint_grid$relay=='TL'
    stopifnot(sum(observed$obsjoint[mh])==3508L,sum(observed$obsjoint[mh_tl])==1576L)
    mhstat<-reciprocity_summary(1576/3508,matrix(rowSums(jm[,mh_tl,drop=FALSE])/rowSums(jm[,mh,drop=FALSE]),ncol=1),'TL_relay_share_MH_containing')
    mhstat$model<-model;mhstat$observed_MH_chains<-3508L;mhstat$null_mean_MH_chains<-mean(rowSums(jm[,mh,drop=FALSE]));mh_rows[[model]]<-mhstat
    # Layer/move diagnostics; bucket incidences are intentionally not called proposal counts.
    move_names<-c('asymmetric_double','mutual_double','triangle_reverse','asymmetric_block','mutual_block','coupled_block','coupled_large','global_joint','targeted_joint_MH')
    dd<-lapply(cc,`[[`,'diagnostics');sumfield<-function(f)Reduce(`+`,lapply(dd,`[[`,f))
    mr<-data.frame(model=model,move=move_names,attempted=sumfield('attempts'),accepted=sumfield('accepted'),graph_changed=sumfield('changed'));mr$acceptance_rate<-mr$accepted/mr$attempted;move_rows[[model]]<-mr
    br<-expand.grid(target_domain=domains,source_domain=domains,layer=c('asymmetric','mutual'),move=move_names,stringsAsFactors=FALSE);br$model<-model;br$candidate_incidences<-sumfield('bucket_attempt');br$accepted_incidences<-sumfield('bucket_accept');bucket_rows[[model]]<-br[br$candidate_incidences>0,]
    tr<-data.frame(model=model,source=rep(ids,each=n),target=rep(ids,times=n),observed_arc=as.vector(t(A))==1,arc_presence_changes=sumfield('arc_turnover'),arc_saved_frequency=sumfield('arc_frequency')/10000,mutual_presence_changes=sumfield('dyad_turnover'),mutual_saved_frequency=sumfield('dyad_frequency')/10000)
    for(ch in 1:4)tr[[paste0('arc_frequency_chain',ch)]]<-dd[[ch]]$arc_frequency/2500
    turnover_rows[[model]]<-tr[tr$arc_presence_changes>0|tr$arc_saved_frequency>0|tr$observed_arc|tr$mutual_presence_changes>0,]
    write.csv(jt,file.path(reportdir,paste0('joint_',model,'_512.csv')),row.names=FALSE)
    write.csv(pt,file.path(reportdir,paste0('joint_proportions_',model,'_512.csv')),row.names=FALSE)
  }
  gates<-do.call(rbind,gate_rows);diags<-do.call(rbind,diagnostics);stabs<-do.call(rbind,stability);moves<-do.call(rbind,move_rows);buckets<-do.call(rbind,bucket_rows);turnover<-do.call(rbind,turnover_rows);benches<-do.call(rbind,bench_rows);supports<-do.call(rbind,support_rows);roles<-do.call(rbind,role_rows);audits<-do.call(rbind,audit_rows);tails<-do.call(rbind,tail_rows);mh_roles<-do.call(rbind,mh_rows)
  for(m in c('C','D'))roles$q_bh[roles$model==m]<-p.adjust(roles$p_empirical[roles$model==m],'BH')
  occupancy<-do.call(rbind,lapply(c('C','D'),function(m){tr<-turnover[turnover$model==m,];data.frame(model=m,arc_pairs_visited=sum(tr$arc_saved_frequency>0),mutual_pairs_visited=sum(tr$mutual_saved_frequency>0),observed_arcs_without_turnover=sum(tr$observed_arc&tr$arc_presence_changes==0),arcs_in_every_saved_graph=sum(tr$arc_saved_frequency==1),max_chain_arc_occupancy_gap=max(apply(tr[paste0('arc_frequency_chain',1:4)],1,function(x)diff(range(x)))))}))
  # One row per diagnostic: trace, running mean and autocorrelation.
  for(m in c('C','D')){
    cc<-chains[[m]];slow<-diags[diags$model==m&diags$kind=='joint'&diags$constant==0&diags$nonzero_draws>=100,];slow<-slow$statistic[which.min(slow$ess_bulk)]
    panels<-c('030T','300','connected','mutual_mix_l1',slow)
    png(file.path(reportdir,paste0('mcmc_diagnostics_',m,'.png')),width=2100,height=2200,res=180)
    par(mfrow=c(5,3),mar=c(4.2,4.4,2.6,1),mgp=c(2,.65,0),oma=c(0,0,2,0),cex=.75)
    cols<-c('#0072B2','#D55E00','#009E73','#CC79A7')
    for(st in panels){x<-sapply(cc,function(z)if(st%in%colnames(z$stats))z$stats[,st] else z$joint[,st]);matplot(x,type='l',lty=1,col=adjustcolor(cols,.5),xlab='Saved draw within chain',ylab=st,main=paste(st,'trace'))
      cm<-apply(x,2,function(y)cumsum(y)/seq_along(y));matplot(cm,type='l',lty=1,col=cols,xlab='Saved draw within chain',ylab='Cumulative mean',main='Running mean');legend('topright',legend=paste('Chain',1:4),col=cols,lty=1,bty='n',cex=.7)
      aa<-sapply(1:4,function(j)as.numeric(acf(x[,j],lag.max=30,plot=FALSE)$acf));matplot(0:30,aa,type='l',lty=1,col=cols,xlab='Lag (saved draws)',ylab='Autocorrelation',main='Within-chain ACF');abline(h=0,col='grey70')
    };mtext(paste('Null',m,'- saved graph diagnostics'),outer=TRUE,cex=1);dev.off()
  }
  readme<-data.frame(topic=c('Contents','Network','Deg+Rec (C)','Deg+Mix+Rec (D)','Sampling','Validation run','Validation status C','Validation status D','Empirical p','Class tests','021C cells','021C proportions','Connected triads','Blank O/E or z','Move and bucket counts','Methods'),detail=c(
    'Results and diagnostics for the two reciprocity-preserving ensembles, 10,000 graphs each.',
    '244 nodes, including 8 domain aggregates; 1,857 directed links; 74 mutual dyads.',
    "Fixes each node's in-degree, out-degree and mutual degree.",
    'Fixes the same degrees and the global directed domain mixing matrix.',
    'Four chains of 2,500 graphs after 2,000,000 warm-up proposals. Spacing is 50,000 proposals for C and 100,000 for D. Draws are dependent.',
    'Four chains of 250 graphs per ensemble, with separate seeds, 5,000,000 warm-up proposals and spacing of 100,000.',
    model_status['C'],model_status['D'],
    'Two-sided: (1 + draws at least as far from the null mean as the observed value)/(B + 1).',
    'q_bh_connected13 adjusts the 13 connected classes (primary). q_bh adjusts all 16 classes (sensitivity).',
    'BH across 512 cells. For D, also across the 288 cells that are feasible under the fixed mixing matrix.',
    'Each graph is scaled by its own 021C total. Marginal shares use BH across 24 tests per model.',
    'Connected = W - 2T. W is fixed at 48,963 in both ensembles, so the deficit comes from triangles (T).',
    'The null mean or variance is zero.',
    'Counts include warm-up proposals. Bucket counts are selected links, not proposals.',
    'docs/null_models.md'),stringsAsFactors=FALSE)
  manifest<-do.call(rbind,lapply(c('C','D'),function(m)do.call(rbind,lapply(1:4,function(ch){z<-chains[[m]][[ch]];data.frame(model=m,chain=ch,seed=z$seed,warmup=z$burn,spacing=z$thin,saved=z$draws,starting_state=z$start_note,kernel_md5=unname(z$kernel_md5))}))))
  sheets<-list(Readme=readme,Validation=gates,Run_manifest=manifest,Tiny_state_tests=observed$tiny,Independent_audits=audits,MCMC_graph=diags[diags$kind=='graph',],MCMC_joint=diags[diags$kind=='joint',],Longer_run_check=stabs,Tail_MC_diagnostics=tails,Move_attempts=moves,Bucket_attempts=buckets,Edge_dyad_turnover=turnover,Triads_C=classes$C,Triads_D=classes$D,Triads_C_prefix1000=prefix$C,Triads_D_prefix1000=prefix$D,Triads_C_long1000=val_classes$C,Triads_D_long1000=val_classes$D,Connected=benches,Joint_support=supports,Marginal_proportions=roles,MH_containing_TL_relay=mh_roles,Joint_C=joint_tables$C,Joint_D=joint_tables$D,Joint_proportions_C=props_tables$C,Joint_proportions_D=props_tables$D)
  for(m in c('C','D'))sheets[[paste0('Draws_',m)]]<-cbind(chain=rep(1:4,each=2500),draw=rep(1:2500,4),pooled(chains[[m]])[,1:24])
  sheets$Occupancy_diagnostics<-occupancy
  sheets$Regression_tests<-regression
  sheets$Local_state_tests<-local_reachability
  wb<-createWorkbook(creator='HIPs R analysis')
  header<-createStyle(fontColour='#FFFFFF',fgFill='#17365D',textDecoration='bold',wrapText=TRUE,valign='center')
  numericstyle<-createStyle(numFmt='0.000000');integerstyle<-createStyle(numFmt='#,##0');textstyle<-createStyle(wrapText=TRUE,valign='top')
  for(nm in names(sheets)){
    d<-as.data.frame(sheets[[nm]]);addWorksheet(wb,nm,gridLines=FALSE);writeData(wb,nm,d,headerStyle=header,withFilter=nm!='Readme',keepNA=FALSE);freezePane(wb,nm,firstRow=TRUE)
    setRowHeights(wb,nm,1,36);setColWidths(wb,nm,cols=seq_len(ncol(d)),widths=18)
    textcols<-which(!vapply(d,is.numeric,logical(1)));if(length(textcols))setColWidths(wb,nm,textcols,widths=26)
    numcols<-which(vapply(d,is.numeric,logical(1)));if(length(numcols)&&nrow(d))addStyle(wb,nm,numericstyle,rows=2:(nrow(d)+1),cols=numcols,gridExpand=TRUE,stack=TRUE)
    intcols<-which(names(d)%in%c('observed','B','exceedances','draw','chain','vertices','arcs','mutual_dyads','attempted','accepted','graph_changed','candidate_incidences','accepted_incidences','saved_graphs','saved','warmup','spacing'))
    if(length(intcols)&&nrow(d)&&!grepl('proportion',nm,ignore.case=TRUE))addStyle(wb,nm,integerstyle,rows=2:(nrow(d)+1),cols=intcols,gridExpand=TRUE,stack=TRUE)
    if(nm=='Readme'){setColWidths(wb,nm,1,28);setColWidths(wb,nm,2,115);addStyle(wb,nm,textstyle,rows=2:(nrow(d)+1),cols=1:2,gridExpand=TRUE,stack=TRUE);setRowHeights(wb,nm,2:(nrow(d)+1),heights=48)}
    if(nm=='Validation'){setColWidths(wb,nm,which(names(d)=='status'),65)}
  }
  workbook_path<-file.path(outdir,'reciprocity_null_ensembles.xlsx');saveWorkbook(wb,workbook_path,overwrite=TRUE)
  # Numeric read-back: class names preserve leading zeros as text, every reported value survives export.
  for(m in c('C','D')){
    back<-read.xlsx(workbook_path,sheet=paste0('Triads_',m));stopifnot(identical(back$statistic,cls))
    for(nm in names(classes[[m]])[-1])stopifnot(isTRUE(all.equal(back[[nm]],classes[[m]][[nm]],tolerance=1e-12,check.attributes=FALSE)))
    for(nm in c(paste0('Joint_',m),paste0('Joint_proportions_',m))){
      back<-read.xlsx(workbook_path,sheet=nm);expect<-sheets[[nm]]
      for(col in names(expect))stopifnot(isTRUE(all.equal(back[[col]],expect[[col]],tolerance=1e-12,check.attributes=FALSE)))
    }
  }
  summary<-list(validation=gates,classes=classes,connected=benches,joint_support=supports,mcmc=diags,stability=stabs,moves=moves,audits=audits,roles=roles,mh_roles=mh_roles,tails=tails,manifest=manifest,occupancy=occupancy,workbook=workbook_path)
  saveRDS(summary,file.path(reportdir,'summary.rds'));write.csv(gates,file.path(reportdir,'validation.csv'),row.names=FALSE);write.csv(diags,file.path(reportdir,'mcmc_diagnostics.csv'),row.names=FALSE);write.csv(stabs,file.path(reportdir,'longer_run_check.csv'),row.names=FALSE)
  cat('\nVALIDATION\n');print(gates);cat('\nCLASS RESULTS\n');print(classes);cat('\nCONNECTED\n');print(benches);cat('\nDOMAIN SUPPORT\n');print(supports);cat('\nLARGEST LONGER-RUN DIFFERENCES\n');print(stabs[order(-abs(stabs$standardized_difference)),][1:8,]);cat('\nWORKBOOK:',workbook_path,'\n')
})

# ------------------------------------------------------------------------------
# Part 2: short report
# ------------------------------------------------------------------------------
local({
  suppressPackageStartupMessages(library(openxlsx))
  d<-'outputs/reciprocity';s<-readRDS(file.path(d,'summary.rds'))
  stopifnot(all(grepl('^PASS',s$validation$status)))
  label<-c(C='Deg+Rec',D='Deg+Mix+Rec')
  lines<-character();emit<-function(...)lines<<-c(lines,unlist(lapply(list(...),function(x)c(x,'')),use.names=FALSE))
  fmt<-function(x,n=3)ifelse(is.na(x),'NA',formatC(x,digits=n,format='f',big.mark=','))
  pv<-function(x)ifelse(is.na(x),'NA',formatC(x,digits=4,format='f'))
  tablemd<-function(x){
    x<-as.data.frame(x,check.names=FALSE);x[]<-lapply(x,as.character)
    lines<<-c(lines,paste0('| ',paste(names(x),collapse=' | '),' |'),paste0('| ',paste(rep('---',ncol(x)),collapse=' | '),' |'),apply(x,1,function(r)paste0('| ',paste(r,collapse=' | '),' |')),'')
  }
  emit('# Reciprocity-preserving ensembles',
       'Results for Deg+Rec (C) and Deg+Mix+Rec (D), 10,000 graphs each. The [methods note](../../docs/null_models.md) describes the sampler. Full results are in the [workbook](../tables/reciprocity_null_ensembles.xlsx).')
  v<-s$validation
  emit('## Diagnostics','Every saved graph met its degree and mixing constraints. R-hat below 1.01 and bulk ESS above 400 were required for the assessed statistics.')
  tablemd(data.frame(Ensemble=label[v$model],`Largest R-hat`=fmt(v$max_assessed_rhat,4),`Smallest bulk ESS`=fmt(v$min_assessed_bulk_ess,0),check.names=FALSE))
  emit('C has 20 rare 021C cells, each present in fewer than 100 draws, that were not assessed. Trace plots: [Deg+Rec](mcmc_diagnostics_C.png), [Deg+Mix+Rec](mcmc_diagnostics_D.png).')
  emit('## Triad census','O/E is the observed count divided by the null mean. q is adjusted across the 13 connected classes. The smallest possible p-value is 1/10,001.')
  x<-s$classes$C;y<-s$classes$D;y<-y[match(x$statistic,y$statistic),]
  tablemd(data.frame(Class=x$statistic,Observed=fmt(x$observed,0),`Deg+Rec O/E`=fmt(x$oe),`Deg+Rec q`=pv(x$q_bh_connected13),`Deg+Mix+Rec O/E`=fmt(y$oe),`Deg+Mix+Rec q`=pv(y$q_bh_connected13),check.names=FALSE))
  focal<-c('030T','120D','120U','210','300')
  stopifnot(all(x$oe[x$statistic%in%focal]>1),all(y$oe[y$statistic%in%focal]>1),all(x$q_bh_connected13[x$statistic%in%focal]<.05),all(y$q_bh_connected13[y$statistic%in%focal]<.05))
  emit('Classes 030T, 120D, 120U, 210 and 300 are over-represented under both ensembles.')
  b<-s$connected
  emit('## Connected triads')
  tablemd(data.frame(Ensemble=label[b$model],Observed=fmt(b$observed,0),`Null mean`=fmt(b$null_mean,1),`O/E`=fmt(b$oe),z=fmt(b$z,1),p=pv(b$p_empirical),check.names=FALSE))
  emit('Connected triads equal W - 2T, where W counts undirected two-link paths and T counts triangles. W is fixed in both ensembles, so the deficit comes from the higher number of triangles in the observed network.')
  u<-s$joint_support
  emit('## 021C domain combinations')
  tablemd(data.frame(Ensemble=label[u$model],`Observed combinations`=u$observed,`Null mean`=fmt(u$null_mean,1),`O/E`=fmt(u$oe),p=pv(u$p_empirical),check.names=FALSE))
  emit('The observed network also has fewer 021C chains than expected, which can lower the number of combinations. All 512 cells are in the workbook and the joint CSV files.')
  tl<-s$roles[s$roles$statistic=='relay:TL',];mh<-s$mh_roles
  emit('## Technological relay share')
  tablemd(data.frame(Chains=rep(c('All 021C','Containing an MH hazard'),c(nrow(tl),nrow(mh))),Ensemble=label[c(tl$model,mh$model)],`Observed %`=fmt(100*c(tl$observed,mh$observed),2),`Null mean %`=fmt(100*c(tl$null_mean,mh$null_mean),2),`Unadjusted p`=pv(c(tl$p_empirical,mh$p_empirical)),check.names=FALSE))
  emit('Table S8 gives q-values adjusted across all five ensembles and both chain groups. For these two ensembles, no relay share is significant after that adjustment.')
  writeLines(lines,file.path(d,'summary.md'),useBytes=TRUE)
  cat('Wrote ',file.path(d,'summary.md'),' (',length(lines),' lines)\n',sep='')
})
