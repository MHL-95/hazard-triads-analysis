# ==============================================================================
# 39_reciprocity_null_ensembles.R
# Sample Deg+Rec (C) and Deg+Mix+Rec (D) with four chains per ensemble.
# Set WAVE2_MODE to pilot, production (default) or validation.
# See docs/null_models.md for settings and commands.
# ==============================================================================
local({
  suppressPackageStartupMessages({library(igraph);library(openxlsx);library(Rcpp)})
  root<-getwd();if(!file.exists(file.path(root,'data/raw/nodes_0920.xlsx')))stop('Run from the project root')
  env<-environment()
  source(file.path(root,'R/39_reciprocity_validation.R'),local=env)
  Rcpp::sourceCpp(file.path(root,'R/39_reciprocity_kernel.cpp'),env=env)
  cls<-c('003','012','102','021D','021U','021C','111D','111U','030T','030C','201','120D','120U','120C','210','300')
  closed<-match(c('030T','030C','120D','120U','120C','210','300'),cls)
  nodes<-read.xlsx(file.path(root,'data/raw/nodes_0920.xlsx'))
  edges<-unique(read.xlsx(file.path(root,'data/raw/edges_0920.xlsx'))[c('source','target')]);edges<-edges[edges$source!=edges$target,]
  g<-simplify(graph_from_data_frame(edges,directed=TRUE,vertices=nodes[c('id','label_en','domain')]))
  stopifnot(vcount(g)==244,ecount(g)==1857,abs(edge_density(g)-.0313195709)<1e-9,abs(reciprocity(g)-.0796984383)<1e-9,dyad_census(g)$mut==74,dyad_census(g)$asym==1709)
  obs<-as.integer(triad_census(g));stopifnot(identical(obs,c(2004804L,331725L,14186L,8583L,16254L,8940L,1826L,931L,3296L,68L,78L,369L,254L,79L,46L,5L)))
  A<-as.matrix(as_adjacency_matrix(g,sparse=FALSE));storage.mode(A)<-'integer'
  domains<-sort(unique(V(g)$domain));dom<-match(V(g)$domain,domains)-1L;n<-vcount(g);nd<-length(domains)
  joint_names<-as.vector(t(outer(as.vector(t(outer(domains,domains,paste,sep='->'))),domains,paste,sep='->')))
  stopifnot(length(joint_names)==512L)
  obsjoint<-recip_joint(A,dom);stopifnot(sum(obsjoint)==8940L,sum(obsjoint>0)==196L)
  ref_in<-degree(g,mode='in');ref_out<-degree(g,mode='out');ref_mut<-rowSums(A*t(A))
  mixing<-function(E)tabulate(dom[E[,1]]*nd+dom[E[,2]]+1L,nbins=nd^2)
  ref_mix<-mixing(as_edgelist(g,names=FALSE))
  ref_mutmix<-mixing(which(A==1L&t(A)==1L,arr.ind=TRUE))
  ref_node_domain<-function(B)c(sapply(0:(nd-1),function(d)rowSums(B[,dom==d,drop=FALSE])),sapply(0:(nd-1),function(d)colSums(B[dom==d,,drop=FALSE])))
  baseline_node_domain<-ref_node_domain(A)
  mode<-Sys.getenv('WAVE2_MODE','production');stopifnot(mode%in%c('pilot','production','validation'));base_seed<-20250920L;set.seed(base_seed)
  seeds<-matrix(sample.int(.Machine$integer.max,8),4,2,dimnames=list(NULL,c('C','D')))
  if(mode=='validation')seeds<-matrix(sample.int(.Machine$integer.max,8),4,2,dimnames=list(NULL,c('C','D')))
  dirbase<-file.path(root,'outputs/cache/reciprocity');dir.create(dirbase,recursive=TRUE,showWarnings=FALSE)
  tinyfile<-file.path(dirbase,'tiny_validation.rds')
  if(!file.exists(tinyfile)){cat('Exhaustive tiny-state validation...\n');tiny<-reciprocity_tiny_tests();print(tiny);saveRDS(tiny,tinyfile)}else tiny<-readRDS(tinyfile)
  draws<-as.integer(Sys.getenv('WAVE2_DRAWS',if(mode=='pilot')'150' else '2500'))
  thin<-as.integer(Sys.getenv('WAVE2_THIN',if(mode=='pilot')'10000' else '50000'))
  burn<-as.integer(Sys.getenv('WAVE2_BURN',if(mode=='pilot')'200000' else '2000000'))
  run_dir<-file.path(dirbase,paste0(mode,'_b',burn,'_t',thin,'_n',draws));dir.create(run_dir,showWarnings=FALSE)
  kernel_hash<-tools::md5sum(file.path(root,'R/39_reciprocity_kernel.cpp'))
  chains_requested<-as.integer(strsplit(Sys.getenv('WAVE2_CHAINS','1,2,3,4'),',',fixed=TRUE)[[1]])
  models_requested<-strsplit(Sys.getenv('WAVE2_MODELS','C,D'),',',fixed=TRUE)[[1]]
  stopifnot(all(chains_requested%in%1:4),all(models_requested%in%c('C','D')),draws>0L,thin>0L,burn>0L,burn%%10L==0L)
  observed_data<-list(nodes=nodes,g=g,A=A,domains=domains,dom=dom,obs=obs,obsjoint=obsjoint,classes=cls,joint_names=joint_names,seeds=seeds,ref_mix=ref_mix,base_seed=base_seed,tiny=tiny)
  observed_path<-file.path(dirbase,'observed.rds')
  if(!file.exists(observed_path))saveRDS(observed_data,observed_path) else {
    old_observed<-readRDS(observed_path)
    stopifnot(identical(old_observed$obs,obs),identical(old_observed$A,A),identical(old_observed$dom,dom))
  }
  audit_snapshot<-function(snapshot,model){
    el<-snapshot$edges;gr<-graph_from_edgelist(el,directed=TRUE)
    if(vcount(gr)<n)gr<-add_vertices(gr,n-vcount(gr))
    V(gr)$name<-V(g)$name
    stopifnot(is_simple(gr),vcount(gr)==n,ecount(gr)==1857,identical(degree(gr,mode='in'),ref_in),identical(degree(gr,mode='out'),ref_out))
    B<-as.matrix(as_adjacency_matrix(gr,sparse=FALSE));stopifnot(identical(as.numeric(rowSums(B*t(B))),as.numeric(ref_mut)))
    if(model=='D')stopifnot(identical(mixing(el),ref_mix))
    census<-as.integer(triad_census(gr));stopifnot(sum(census)==choose(n,3),sum(snapshot$joint)==census[6])
    T<-sum(census[closed]);connected<-sum(census[4:16]);W<-sum(choose(degree(gr,mode='in')+degree(gr,mode='out')-ref_mut,2));stopifnot(W==48963,connected==W-2*T)
    mu_mix<-tabulate(dom[el[B[cbind(el[,2],el[,1])]>0,1]]*nd+dom[el[B[cbind(el[,2],el[,1])]>0,2]]+1L,nbins=nd^2)
    c(census,connected=connected,wedges=W,triangles=T,support=sum(snapshot$joint>0),edge_overlap=snapshot$edge_overlap,mutual_overlap=snapshot$mutual_overlap,node_domain_l1=sum(abs(ref_node_domain(B)-baseline_node_domain)),mutual_mix_l1=sum(abs(mu_mix-ref_mutmix)),mu_mix,mixing(el))
  }
  for(model in models_requested)for(chain in chains_requested){
    if(mode=='production'&&!nzchar(Sys.getenv('WAVE2_THIN'))){
      thin<-if(model=='C')50000L else 100000L
      run_dir<-file.path(dirbase,paste0(mode,'_b',burn,'_t',thin,'_n',draws));dir.create(run_dir,showWarnings=FALSE)
    }
    path<-file.path(run_dir,paste0(model,'_chain',chain,'.rds'))
    if(file.exists(path)){
      cached<-readRDS(path)
      input_hash<-tools::md5sum(file.path(root,c('data/raw/nodes_0920.xlsx','data/raw/edges_0920.xlsx')))
      if(!identical(unname(cached$kernel_md5),unname(kernel_hash))||!identical(unname(cached$input_md5),unname(input_hash)))stop('Kernel or input mismatch: refusing to reuse ',path)
      stopifnot(identical(cached$node_ids,V(g)$name),cached$seed==seeds[chain,model],cached$draws==draws,cached$burn==burn,cached$thin==thin)
      cat('Using existing ',path,'\n');next
    }
    cat('START ',model,' chain ',chain,' seed ',seeds[chain,model],' burn ',burn,' thin ',thin,' draws ',draws,'\n',sep='');flush.console()
    startA<-A;start_note<-'observed graph'
    # Production starts from four dispersed valid pilot endpoints. The exact start
    # matrix is stored, so later checks do not need the pilot files.
    pilot_path<-file.path(dirbase,'pilot_b400000_t20000_n200',paste0(model,'_chain',chain,'.rds'))
    if(mode=='production' && file.exists(pilot_path)){
      pp<-readRDS(pilot_path);pick<-switch(as.character(chain),'1'=which.min(pp$stats[,'030T']),'2'=which.max(pp$stats[,'030T']),'3'=which.min(pp$stats[,'support']),'4'=which.max(pp$stats[,'support']))
      startA<-matrix(0L,n,n);startA[pp$graphs[[pick]]]<-1L;start_note<-paste('dispersed pilot state',pick,'from',basename(pilot_path))
    }
    handle<-recip_new(startA,dom,model=='D',seeds[chain,model]);burntrace<-list()
    for(b in seq_len(10L)){s<-recip_advance(handle,as.integer(burn/10),FALSE);burntrace[[b]]<-c(iteration=s$iteration,audit_snapshot(s,model))}
    stats<-matrix(NA_real_,draws,152,dimnames=list(NULL,c(cls,'connected','wedges','triangles','support','edge_overlap','mutual_overlap','node_domain_l1','mutual_mix_l1',paste0('mutual_mix_',seq_len(64)),paste0('all_mix_',seq_len(64)))))
    joints<-matrix(0L,draws,512,dimnames=list(NULL,joint_names));graphs<-vector('list',draws)
    t0<-proc.time()[3]
    for(i in seq_len(draws)){
      s<-recip_advance(handle,thin,TRUE);stats[i,]<-audit_snapshot(s,model);joints[i,]<-s$joint;graphs[[i]]<-s$edges
      if(i%%50==0){cat(sprintf('%s chain %d: %d/%d, %.1fs\n',model,chain,i,draws,proc.time()[3]-t0));flush.console()}
    }
    result<-list(model=model,chain=chain,seed=seeds[chain,model],base_seed=base_seed,burn=burn,thin=thin,draws=draws,stats=stats,joint=joints,graphs=graphs,burn_trace=do.call(rbind,burntrace),diagnostics=recip_diagnostics(handle),node_ids=V(g)$name,start_matrix=startA,start_note=start_note,validation='Every saved graph independently checked in R/igraph; every snapshot also checked in C++',session=sessionInfo(),kernel_md5=kernel_hash,input_md5=tools::md5sum(file.path(root,c('data/raw/nodes_0920.xlsx','data/raw/edges_0920.xlsx'))))
    saveRDS(result,path,compress='gzip');cat('SAVED ',path,'\n')
  }
  # Overlaps are relative to each chain's own starting graph.
  cat('Requested chains complete. Run R/39b_reciprocity_report.R after the final C, D and validation runs.\n')
})
