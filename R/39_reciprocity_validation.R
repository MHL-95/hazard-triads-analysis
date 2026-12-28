# ==============================================================================
# 39_reciprocity_validation.R
# Sampler tests and MCMC summary functions. Sourcing this file writes nothing.
# ==============================================================================
reciprocity_tiny_tests <- function() {
  permutations <- function(v) {
    if(length(v)==0L)return(list(integer()))
    unlist(lapply(seq_along(v),function(i)lapply(permutations(v[-i]),function(w)c(v[i],w))),recursive=FALSE)
  }
  pairings <- function(v) {
    if(!length(v))return(list(matrix(integer(),0,2)))
    unlist(lapply(2:length(v),function(j)lapply(pairings(v[-c(1,j)]),function(w)rbind(c(v[1],v[j]),w))),recursive=FALSE)
  }
  results <- list();tested<-0L
  for(n in c(3L,4L)) {
    ij<-which(row(matrix(0,n,n))!=col(matrix(0,n,n)),arr.ind=TRUE)
    graphmask<-function(a)sum(a[ij]*2^(seq_len(nrow(ij))-1L))
    matrices<-lapply(0:(2^nrow(ij)-1L),function(mask){a<-matrix(0L,n,n);a[ij]<-as.integer(intToBits(mask))[seq_len(nrow(ij))];a})
    d<-rep(0:1,length.out=n)
    signature<-function(a,D){base<-c(colSums(a),rowSums(a),rowSums(a*t(a)));if(D){mx<-matrix(0,2,2);for(i in 1:n)for(j in 1:n)mx[d[i]+1,d[j]+1]<-mx[d[i]+1,d[j]+1]+a[i,j];base<-c(base,mx)};paste(base,collapse=',')}
    for(D in c(FALSE,TRUE)) {
      keys<-vapply(matrices,signature,character(1),D=D);groups<-split(seq_along(matrices),keys)
      selected<-Filter(function(ix){a<-matrices[[ix[1]]];ma<-sum(a*(1-t(a)));mm<-sum(a*t(a))/2;length(ix)>1 && ma<=4 && mm<=2},groups)
      group_ok<-0L;state_ok<-0L;null_probability<-numeric()
      for(ix in selected){
        # Enumerate every labelled target permutation and every mutual-stub matching,
        # from each member, including proposals rejected by the domain constraint.
        for(index in ix){
          a<-matrices[[index]];aa<-which(a==1&t(a)==0,arr.ind=TRUE);mm<-which(a==1&t(a)==1&upper.tri(a),arr.ind=TRUE)
          pp<-permutations(seq_len(nrow(aa)));qq<-pairings(as.vector(t(mm)))
          reached<-integer(length(ix));valid<-0L;denom<-length(pp)*length(qq)
          for(target_order in pp)for(mp in qq){
            b<-matrix(0L,n,n);ok<-TRUE
            if(nrow(mp))for(j in seq_len(nrow(mp))){u<-mp[j,1];v<-mp[j,2];if(u==v||b[u,v]||b[v,u]){ok<-FALSE;break};b[u,v]<-b[v,u]<-1L}
            if(ok&&nrow(aa))for(j in seq_len(nrow(aa))){u<-aa[j,1];v<-aa[target_order[j],2];if(u==v||b[u,v]||b[v,u]){ok<-FALSE;break};b[u,v]<-1L}
            if(!ok||signature(b,D)!=keys[index])next
            location<-match(graphmask(b)+1L,ix);stopifnot(!is.na(location));reached[location]<-reached[location]+1L;valid<-valid+1L
          }
          stopifnot(all(reached>0),length(unique(reached))==1L)
          null_probability<-c(null_probability,1-valid/denom);state_ok<-state_ok+1L
        };group_ok<-group_ok+1L
      }
      results[[length(results)+1L]]<-data.frame(n=n,model=if(D)'D' else 'C',all_graphs=length(matrices),all_constraint_groups=length(groups),nontrivial_groups_tested=group_ok,states_tested=state_ok,full_support=TRUE,uniform_proposal_multiplicity=TRUE,min_self_transition=min(null_probability),max_self_transition=max(null_probability))
    }
  }
  # Check triangle reversal under four-endpoint swaps.
  a<-matrix(0L,3,3);a[cbind(1:3,c(2,3,1))]<-1L;b<-t(a)
  stopifnot(identical(colSums(a),colSums(b)),identical(rowSums(a),rowSums(b)))
  # Directly exercise the same C++ atomic checker used in production: permitted swap,
  # reverse-edge collision, self-loop, duplicate, and mutual-layer occupation.
  a<-matrix(0L,6,6);a[1,2]<-a[3,4]<-1L
  out<-recip_try_swap(a,rep(0L,6),FALSE,0L,1:2,matrix(c(1,4,3,2),2,2,byrow=TRUE));stopifnot(out[1,4]==1,out[3,2]==1,sum(out)==2)
  a[4,1]<-1L;out<-recip_try_swap(a,rep(0L,6),FALSE,0L,1:2,matrix(c(1,4,3,2),2,2,byrow=TRUE));stopifnot(identical(a,out))
  a<-matrix(0L,4,4);a[1,2]<-a[2,1]<-a[3,4]<-a[4,3]<-1L
  out<-recip_try_swap(a,rep(0L,4),FALSE,1L,1:2,matrix(c(1,4,3,2),2,2,byrow=TRUE));stopifnot(sum(out)==4,all(rowSums(out)==1),all(out==t(out)))
  bad<-recip_try_swap(a,rep(0L,4),FALSE,1L,1:2,matrix(c(1,1,3,2),2,2,byrow=TRUE));stopifnot(identical(bad,a))
  a<-matrix(0L,6,6);a[1,2]<-a[3,4]<-1L
  bad<-recip_try_swap(a,rep(0L,6),FALSE,0L,1:2,matrix(c(1,4,1,4),2,2,byrow=TRUE));stopifnot(identical(bad,a))
  bad<-recip_try_swap(a,rep(0L,6),FALSE,0L,1:2,matrix(c(1,4,4,1),2,2,byrow=TRUE));stopifnot(identical(bad,a))
  a[1,4]<-a[4,1]<-1L
  bad<-recip_try_swap(a,rep(0L,6),FALSE,0L,1:2,matrix(c(1,4,3,2),2,2,byrow=TRUE));stopifnot(identical(bad,a))
  do.call(rbind,results)
}

# Exhaustive LOCAL-move reachability, independent of the full-support proposal.
# On <=4 vertices all eligible asymmetric/mutual blocks fit within the kernel's
# limits, so pairwise reachability can be decided by selected old/new edge sets.
reciprocity_local_connectivity_tests <- function() {
  rows<-list()
  for(n in c(3L,4L)){
    ij<-which(row(matrix(0,n,n))!=col(matrix(0,n,n)),arr.ind=TRUE);dom<-rep(0:1,length.out=n)
    graphs<-lapply(0:(2^nrow(ij)-1L),function(mask){a<-matrix(0L,n,n);a[ij]<-as.integer(intToBits(mask))[seq_len(nrow(ij))];a})
    asym<-lapply(graphs,function(a)which(a==1&t(a)==0));mut<-lapply(graphs,function(a)which(a==1&t(a)==1&upper.tri(a)))
    for(D in c(FALSE,TRUE)){
      # Explicit matrix sums avoid relying on weighted tabulate availability.
      keys<-vapply(graphs,function(a){z<-c(colSums(a),rowSums(a),rowSums(a*t(a)));if(D)z<-c(z,vapply(0:3,function(b)sum(a[ij][dom[ij[,1]]*2+dom[ij[,2]]==b]),integer(1)));paste(z,collapse=',')},character(1))
      groups<-Filter(function(x)length(x)>1,split(seq_along(graphs),keys));bad<-0L;bad_padded<-0L;worst<-1L;witness<-''
      for(ix in groups){ma<-length(asym[[ix[1]]]);mm<-length(mut[[ix[1]]]);edges<-padded_edges<-list()
        for(k in 1:(length(ix)-1))for(l in (k+1):length(ix)){
          a<-ix[k];b<-ix[l];ca<-length(setdiff(asym[[a]],asym[[b]]));cm<-length(setdiff(mut[[a]],mut[[b]]))
          local<-FALSE
          if(cm==0){
            if(ma>=3&&ca<=8)local<-TRUE
            if(ca==2){old<-arrayInd(setdiff(asym[[a]],asym[[b]]),c(n,n));if(length(unique(as.vector(old)))==4)local<-TRUE}
          }
          if(ca==0){
            if(mm>=3&&cm<=6)local<-TRUE
            if(cm==2){old<-arrayInd(setdiff(mut[[a]],mut[[b]]),c(n,n));if(length(unique(as.vector(old)))==4)local<-TRUE}
          }
          if((ma>=4&&mm>=2&&ca<=4&&cm<=2)||(ma>=6&&mm>=3&&ca<=6&&cm<=3))local<-TRUE
          if(local)edges[[length(edges)+1L]]<-c(k,l)
          # In a larger graph a 2-mutual/2- or 3-asymmetric change is realizable
          # by the actual 2/4 move, selecting unchanged arcs to fill spare slots.
          if(local||(ma>=2&&mm>=2&&ca<=4&&cm<=2))padded_edges[[length(padded_edges)+1L]]<-c(k,l)
        }
        h<-igraph::make_empty_graph(length(ix),directed=FALSE);if(length(edges))h<-igraph::add_edges(h,as.vector(t(do.call(rbind,edges))))
        nc<-igraph::components(h)$no;worst<-max(worst,nc)
        if(nc>1){bad<-bad+1L;if(witness=='')witness<-paste(ix-1L,collapse=',')}
        h<-igraph::make_empty_graph(length(ix),directed=FALSE);if(length(padded_edges))h<-igraph::add_edges(h,as.vector(t(do.call(rbind,padded_edges))))
        if(igraph::components(h)$no>1)bad_padded<-bad_padded+1L
      }
      stopifnot(bad_padded==0L)
      rows[[length(rows)+1L]]<-data.frame(n=n,model=if(D)'D' else 'C',all_graphs=length(graphs),nontrivial_groups=length(groups),disconnected_under_local_moves=bad,disconnected_with_padded_joint_support=bad_padded,maximum_components=worst,witness_bitmasks=witness)
    }
  };do.call(rbind,rows)
}

reciprocity_regression_tests <- function() {
  parsed<-parse('R/31_triad_null_zscore.R')
  ix<-which(vapply(parsed,function(e)is.call(e)&&identical(e[[1]],as.name('<-'))&&identical(e[[2]],as.name('generate_domainmix_null')),logical(1)))
  stopifnot(length(ix)==1L);env<-new.env();eval(parsed[[ix]],env);env$triad_names<-as.character(1:16)
  env$nullB_one<-function(g,...)list(graph=igraph::delete_edges(g,igraph::E(g)[1]))
  g<-igraph::make_ring(4,directed=TRUE)
  err<-tryCatch(env$generate_domainmix_null(g,1,retry_max=2),error=function(e)conditionMessage(e))
  stopifnot(is.character(err),grepl('no invalid replicate',err))
  env$nullB_one<-function(g,...)list(graph=g)
  stopifnot(identical(as.numeric(env$generate_domainmix_null(g,1)),as.numeric(igraph::triad_census(g))))
  set.seed(392025L);iid<-matrix(rnorm(10000),2500,4);di<-reciprocity_mcmc(iid)
  ar<-apply(iid,2,function(x)as.numeric(stats::filter(x,.9,method='recursive')));da<-reciprocity_mcmc(ar)
  stopifnot(di['rhat']<1.01,di['ess_bulk']>8000,da['ess_bulk']<1500,da['lag1']>.85,all(is.na(reciprocity_summary(0,matrix(0,4,1),'zero')$z)))
  data.frame(test=c('R31_fail_closed','R31_valid_output','iid_MCMC','AR09_MCMC','zero_variance'),passed=TRUE)
}

# Rank-normalized/folded split R-hat; rank bulk ESS and actual-statistic ESS use
# an initial-positive, monotone autocorrelation-pair sequence. Constant summaries
# are marked separately.
reciprocity_mcmc <- function(x) {
  x<-as.matrix(x);n<-nrow(x);m<-ncol(x);stopifnot(m>=2,n>=4)
  if(length(unique(as.vector(x)))==1L)return(c(rhat=NA,ess_bulk=NA,ess_raw=NA,lag1=NA,constant=1))
  split<-function(z)cbind(z[seq_len(floor(n/2)),,drop=FALSE],z[seq.int(n-floor(n/2)+1,n),,drop=FALSE])
  rankz<-function(z)matrix(qnorm((rank(z,ties.method='average')-.375)/(length(z)+.25)),nrow(z),ncol(z))
  rh<-function(z){if(length(unique(as.vector(z)))==1L)return(1);N<-nrow(z);W<-mean(apply(z,2,var));B<-N*var(colMeans(z));if(W==0)return(Inf);sqrt(((N-1)/N*W+B/N)/W)}
  ess<-function(z){
    N<-nrow(z);M<-ncol(z);W<-mean(apply(z,2,var));vp<-(N-1)/N*W+var(colMeans(z));if(vp<=0)return(NA_real_)
    ac<-sapply(seq_len(M),function(j){v<-as.numeric(acf(z[,j],type='covariance',lag.max=N-1,plot=FALSE,demean=TRUE)$acf);v})
    rho<-1-(W-rowMeans(ac))/vp;rho[1]<-1
    pairs<-rho[seq(1,N-1,by=2)]+rho[seq(2,N,by=2)]
    bad<-which(pairs<=0);if(length(bad))pairs<-pairs[seq_len(bad[1]-1L)]
    if(!length(pairs))return(N*M)
    pairs<-cummin(pairs);tau<-max(1,-1+2*sum(pairs));min(N*M,N*M/tau)
  }
  sx<-split(x);rz<-rankz(sx);fold<-rankz(abs(sx-median(sx)))
  lags<-apply(x,2,function(y)if(sd(y)==0)NA_real_ else cor(y[-length(y)],y[-1]))
  c(rhat=max(rh(rz),rh(fold)),ess_bulk=ess(rz),ess_raw=ess(sx),lag1=mean(lags,na.rm=TRUE),constant=0)
}

reciprocity_summary <- function(observed,draws,labels,family13=NULL) {
  draws<-as.matrix(draws);mu<-colMeans(draws);s<-apply(draws,2,sd);B<-nrow(draws)
  tails<-vapply(seq_along(mu),function(j)sum(abs(draws[,j]-mu[j])>=abs(observed[j]-mu[j])-1e-10),integer(1))
  p<-(tails+1)/(B+1);q<-p.adjust(p,'BH');q13<-rep(NA_real_,length(mu));if(!is.null(family13))q13[family13]<-p.adjust(p[family13],'BH')
  z<-ifelse(s>0,(observed-mu)/s,NA_real_)
  data.frame(statistic=labels,observed=as.numeric(observed),null_mean=mu,null_sd=s,oe=ifelse(mu>0,observed/mu,NA_real_),z=z,exceedances=tails,p_empirical=p,q_bh=q,q_bh_connected13=q13,B=B,min=apply(draws,2,min),max=apply(draws,2,max),row.names=NULL)
}
