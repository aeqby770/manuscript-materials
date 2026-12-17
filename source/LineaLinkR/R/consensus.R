# Reciprocal best matches between ordered receiver comparisons.
ChooseReceiverScale <- function(fits,resolutions,observations=NULL,min_cells=5L) {
  stopifnot(length(fits)==length(resolutions),length(fits)>=2L,!anyDuplicated(resolutions))
  structures <- lapply(fits,function(x) {
    s <- data.table::as.data.table(x$fork_contrasts)
    list(labels=stats::setNames(x$event_lineage_clusters,x$cells),
         pairs=if(nrow(s))unique(s[!is.na(sibling_children),.(child=as.integer(child),sister=as.integer(sibling_children))]) else data.frame(child=integer(),sister=integer()))
  })
  edge <- data.table::CJ(i=seq_along(fits),j=seq_along(fits))[i!=j]
  directed <- edge[,{
    x <- structures[[i]]
    y <- structures[[j]]
    w <- MatchReceiverContrast(x$labels,y$labels,x$pairs,y$pairs)
    .(recall=if(nrow(w))mean(w$joint_jaccard) else 0)
  },by=.(i,j)]
  directed[directed,on=.(i=j,j=i),precision:=i.recall]
  directed[,agreement:=2*precision*recall/pmax(precision+recall,.Machine$double.eps)]
  score <- directed[,.(mean_support=mean(agreement)),by=i]
  score[,resolution:=resolutions[i]]
  score[,gap:=abs(resolution-stats::median(resolutions))]
  # In a same-sample level query, a date is estimable only when the
  # two or more sisters each supply the declared cell count.
  if(!is.null(observations)) {
    stopifnot(!is.null(names(observations)),!anyDuplicated(names(observations)),
      !anyNA(observations),setequal(names(observations),fits[[1]]$cells),min_cells>0L)
    support <- vapply(fits,function(z) {
      time <- observations[z$cells]
      labels <- z$event_lineage_clusters
      paths <- z$event_lineage_paths
      units <- attr(z$fork_contrasts,"event_units")$units
      tested <- lapply(units,function(u) {
        sides <- sort(unique(u$children))
        count <- vapply(sides,function(side) {
          subtree <- unique(unlist(lapply(paths,function(path)path[cumsum(path==side)>0L])))
          tabulate(match(time[labels%in%subtree],unique(time)),nbins=length(unique(time)))
        },integer(length(unique(time))))
        dim(count) <- c(length(unique(time)),length(sides))
        rowSums(count>=min_cells)>=2L
      })
      if(!length(tested))return(0)
      sum(Reduce("|",tested))
    },numeric(1))
    score[,observed_groups:=support[i]]
    data.table::setorder(score,-observed_groups,-mean_support,gap,resolution)
  } else data.table::setorder(score,-mean_support,gap,resolution)
  list(resolution=score$resolution[1L],scores=as.data.frame(score),comparisons=as.data.frame(directed))
}

# Transport an ordered daughter comparison across partitions of the same cells.
# The carrier tree supplies coordinates; cell overlaps determine how much evidence transfers.
ConsensusForkEvidence <- function(fits, resolutions, reference=NULL,
                                  aggregation=c("transport","equal","individual")) {
  aggregation <- match.arg(aggregation)
  stopifnot(is.list(fits), length(fits)==length(resolutions),length(fits)>=2L,
            all(is.finite(resolutions)), !anyDuplicated(resolutions))
  choice <- ChooseReceiverScale(fits,resolutions)
  if(is.null(reference)) reference <- choice$resolution
  pos <- match(reference,resolutions)
  if(is.na(pos)) stop("Reference must be one of the fitted resolutions.")
  anchor <- fits[[pos]]
  check_fit <- function(fit) {
    stopifnot(!is.null(fit$event_lineage_clusters),length(fit$cells)==length(fit$event_lineage_clusters),
      !anyDuplicated(fit$cells),setequal(fit$cells,anchor$cells),
      identical(fit$celltypes[match(anchor$cells,fit$cells)],anchor$celltypes),
      identical(fit$pair_gene_map,anchor$pair_gene_map))
    invisible(TRUE)
  }
  invisible(lapply(fits,check_fit))
  readout <- function(fit) {
    rows <- data.table::as.data.table(fit$fork_contrasts)
    if(!nrow(rows))return(data.table::data.table(source=integer(),target=integer(),pair_idx=integer(),
       event_node=integer(),child=integer(),sister=integer(),evaluable=logical(),value=double(),row=integer()))
    if(any(grepl(",",rows$sibling_children,fixed=TRUE)))stop("Supply single-reference contrasts.")
    z <- rows[,.(source,target,pair_idx,event_node,child,sister=as.integer(sibling_children),
                 evaluable,value=event_ranking_score,row=.I)]
    if(anyDuplicated(z,by=c("source","target","pair_idx","child","sister")))
       stop("Duplicate ordered comparison within a model.")
    z
  }
  ref <- readout(anchor)
  base <- stats::setNames(anchor$event_lineage_clusters,anchor$cells)
  if(!nrow(ref))return(list(reference=reference,events=data.frame(),mapping=data.frame(),support=choice$scores))
  query <- unique(ref[!is.na(sister),.(source,target,child,sister)])
  query[,qid:=.I]
  ref[query,on=.(source,target,child,sister),qid:=i.qid]
  aligned <- function(j) {
    fit <- fits[[j]]
    comp <- stats::setNames(fit$event_lineage_clusters,fit$cells)
    alt <- readout(fit)
    pairs <- unique(alt[!is.na(sister),.(source,target,child,sister)])[order(source,target,child,sister)]
    if(!nrow(query))return(list(mapping=data.table::data.table(qid=integer(),resolution=integer()),
      value=rep(NA_real_,nrow(ref)),weight=numeric(nrow(ref))))
    # Match both sides using cell identity alone, separately for each nominated receiver context.
    pairs[,pair_row:=.I]
    map <- query[,{
      cand <- pairs[source==.BY$source & target==.BY$target]
      index <- MatchReceiverContrast(base,comp,.SD,cand)
      .(qid,neighbor=cand$child[index$match_index],control=cand$sister[index$match_index],
        j_child=index$focal_jaccard,j_sister=index$sister_jaccard,overlap=index$joint_jaccard,
        ties=as.integer(index$ties))
    },by=.(source,target)]
    map[,resolution:=resolutions[j]]
    aligned_rows <- ref[,.(row,qid,source,target,pair_idx)]
    aligned_rows[map,on="qid",":="(neighbor=i.neighbor,control=i.control,overlap=i.overlap)]
    aligned_rows[alt[evaluable%in%TRUE & is.finite(value)],
      on=.(source,target,pair_idx,neighbor=child,control=sister),effect:=i.value]
    list(mapping=map,value=aligned_rows$effect,weight=aligned_rows$overlap)
  }
  other <- setdiff(seq_along(fits),pos)
  transported <- lapply(other,aligned)
  values <- cbind(ref$value,do.call(cbind,lapply(transported,"[[","value")))
  weights <- cbind(rep.int(1,nrow(ref)),do.call(cbind,lapply(transported,"[[","weight")))
  weights[!is.finite(values) | !is.finite(weights)] <- 0
  values[!is.finite(values)] <- 0
  matched <- rowSums(weights>0)
  agreement <- rowSums(weights*(sign(values)==sign(ref$value)))/rowSums(weights)
  if(aggregation=="equal")weights <- 1*(weights>0)
  if(aggregation=="individual")weights[,-1L] <- 0
  total <- rowSums(weights)
  estimate <- rowSums(weights*values)/total
  unavailable <- !(ref$evaluable %in% TRUE) | !is.finite(ref$value) | is.na(ref$sister)
  estimate[unavailable] <- NA_real_
  agreement[unavailable] <- NA_real_
  matched[unavailable] <- 0L
  total[unavailable] <- 0
  ref[,":="(consensus_score=estimate,n_resolutions=matched,matched_weight=total,sign_agreement=agreement)]
  mapping <- data.table::rbindlist(lapply(transported,"[[","mapping"))
  mapping[query,on="qid",":="(ref_child=i.child,ref_sister=i.sister)]
  mapping[,reference:=reference]
  data.table::setorder(mapping,qid,resolution)
  list(reference=reference,events=as.data.frame(ref),mapping=as.data.frame(mapping),support=choice$scores)
}

# Calculate the effective number of opportunities from the rank of the
# ordered segment contrast design. Reversals represent the same opportunity.
RankSupportedLigands <- function(effect,ligand,receptor,child,sister,segment,context=NULL) {
  n <- length(effect)
  if(is.null(context)) context <- rep("panel",n)
  stopifnot(length(ligand)==n,length(receptor)==n,length(child)==n,length(sister)==n,
    length(context)==n,all(child!=sister),!anyNA(segment),!anyNA(ligand),!anyNA(receptor))
  size <- table(as.character(segment))
  z <- data.table::data.table(context=as.character(context),ligand=as.character(ligand),partner=as.character(receptor),
     first=pmin(as.character(child),as.character(sister)),last=pmax(as.character(child),as.character(sister)),score=effect)
  ids <- unique(z[,.(context,ligand)])
  d <- z[is.finite(score),.(peak=max(score)),by=.(context,ligand,partner,first,last)]
  if(!nrow(d))return(as.data.frame(ids[,":="(priority=NA_real_,rank=NA_integer_,opportunities=0L,effective=0,partners=0L)]))
  edges <- unique(d[,.(first,last)])
  edges[,unit:=.I]
  stopifnot(all(edges$first%in%names(size)),all(edges$last%in%names(size)))
  contrast <- matrix(0,nrow(edges),length(size))
  ii <- edges$unit
  contrast[cbind(ii,match(edges$first,names(size)))] <- 1/sqrt(as.numeric(size[edges$first]))
  contrast[cbind(ii,match(edges$last,names(size)))] <- -1/sqrt(as.numeric(size[edges$last]))
  design <- contrast/sqrt(rowSums(contrast^2))
  squared <- tcrossprod(design)^2
  d[edges,on=.(first,last),unit:=i.unit]
  ps <- d[,.(s=max(peak),m=.N,eff=min(.N,max(1,.N^2/sum(squared[unit,unit,drop=FALSE])))),
    by=.(context,ligand,partner)]
  ps[,u:={
    pool <- sort(d[context==.BY$context,peak])
    lo <- findInterval(s,pool,left.open=TRUE)
    hi <- findInterval(s,pool)
    prob <- function(k) (exp(lchoose(lo,k)-lchoose(length(pool),k))+exp(lchoose(hi,k)-lchoose(length(pool),k)))/2
    a <- floor(eff)
    prob(a)*(1-eff+a)+prob(ceiling(eff))*(eff-a)
  },by=context]
  ps[,j:=data.table::frank(-u,ties.method="max"),by=.(context,ligand)]
  ans <- ps[,.(priority=1-min(.N*(1-u)/j),opportunities=sum(m),effective=sum(eff),partners=.N),by=.(context,ligand)]
  ans[d[,.(branches=data.table::uniqueN(unit)),by=.(context,ligand)],on=.(context,ligand),branches:=i.branches]
  ans[,priority:=(data.table::frank(priority,ties.method="average")-1+priority)/.N,by=.(context,partners,branches)]
  ans[,branches:=NULL]
  ans[,rank:=data.table::frank(-priority,ties.method="min"),by=context]
  as.data.frame(merge(ids,ans,by=c("context","ligand"),all.x=TRUE))
}

# Match terminal fate frequencies while preserving unit mass for each cell.
BalanceLineageComposition <- function(probability,reference_outcomes,time,
                                       tolerance=1e-9,max_iter=1000L) {
  p <- as.matrix(probability)
  f <- as.matrix(reference_outcomes)
  stopifnot(ncol(p)==ncol(f),nrow(p)==length(time),!anyNA(time),
     all(is.finite(p)),all(p>=0),all(is.finite(f)),all(f>=0),all(rowSums(p)>0),all(rowSums(f)>0))
  prior <- (colSums(f/rowSums(f))+.5)/(nrow(f)+ncol(f)/2)
  p <- p/rowSums(p)
  p <- (p*nrow(f)+rep(prior,each=nrow(p)))/(nrow(f)+1)
  group <- match(time,unique(time))
  err <- Inf
  for(i in seq_len(max_iter)) {
    prob <- rowsum(p,group,reorder=FALSE)/tabulate(group)
    err <- max(abs(sweep(prob,2,prior,"-")))
    if(err<tolerance) break
    tilt <- sweep(1/prob,2,prior,"*")
    p <- p*tilt[group,,drop=FALSE]
    p <- p/rowSums(p)
  }
  if(err>=tolerance)stop("The fate marginals did not converge.")
  dimnames(p) <- dimnames(as.matrix(probability))
  p
}

# Name-based, disjoint structural and assay inputs. Reserved genes cannot
# enter feature selection or library-size denominators of the RNA graph.
ReceiverFeatureRoles <- function(genes,lr_genes,response_genes) {
  key <- toupper(as.character(genes))
  lr <- key%in%toupper(as.character(lr_genes))
  response <- key%in%toupper(as.character(response_genes))
  data.frame(gene=genes,structure=!lr & !response,communication=lr,
    reserved=response & !lr,overlap=lr & response,stringsAsFactors=FALSE)
}

# When local predictions collapse to fewer effective outcomes than observed at
# the terminal date, align their marginal; otherwise keep the query marginal.
AdaptiveLineageComposition <- function(probability, reference_outcomes, time,
                                        effective_neighbors, reference_prior=NULL,
                                        tolerance=1e-9, max_iter=1000L) {
  p <- as.matrix(probability)
  f <- as.matrix(reference_outcomes)
  stopifnot(ncol(f)==ncol(p),length(time)==nrow(p),!anyNA(time),
            all(is.finite(p)),all(p>=0),all(rowSums(p)>0),all(is.finite(f)),
            all(f>=0),all(rowSums(f)>0),length(effective_neighbors)==nrow(p),
            all(is.finite(effective_neighbors)),all(effective_neighbors>=1-1e-10))
  p <- p/rowSums(p)
  target <- (colSums(f/rowSums(f))+.5)/(nrow(f)+ncol(f)/2)
  entropy <- function(x) -sum(x*log(pmax(x,.Machine$double.eps)))
  groups <- unique(time)
  prediction <- p
  summary <- lapply(groups,function(t0) {
    use <- which(time==t0)
    loc <- p[use,,drop=FALSE]
    avg <- colMeans(loc)
    noise <- mean((1-rowSums(loc^2))/pmax(1,effective_neighbors[use]-1))
    variation <- mean(rowSums(sweep(loc,2,avg,"-")^2))
    reliability <- max(0,1-noise/max(variation,.Machine$double.eps))
    if(!is.null(reference_prior)) {
      prior <- as.matrix(reference_prior)[use,,drop=FALSE]
      prior <- prior/rowSums(prior)
      residual <- sweep(prior,2,colMeans(prior),"-")
      prior <- pmax(sweep(residual,2,avg,"+"),0)
      prior <- prior/rowSums(prior)
    } else prior <- matrix(avg,nrow=length(use),ncol=ncol(p),byrow=TRUE)
    loc <- reliability*loc+(1-reliability)*prior
    adjust <- entropy(avg)<entropy(target)
    if(adjust)loc <- BalanceLineageComposition(loc,f,time[use],tolerance,max_iter)
    prediction[use,] <<- loc
    data.frame(time=t0,query_cells=length(use),effective_fates=exp(entropy(avg)),
      terminal_fates=exp(entropy(target)),local_weight=reliability,projected=adjust)
  })
  list(prediction=prediction,diagnostics=do.call(rbind,summary))
}

# The paired difference is defined on every measured split. The time profile
# can refine that estimate over a bounded range on its own log-exposure scale.
ScoreReceiverEffects <- function(events, state, paths, use_profile=TRUE,
                                 use_precision=TRUE, use_gain=TRUE) {
  x <- data.table::as.data.table(events)
  required <- c("event_node","child","sibling_contrast","evaluable",
                "dynamic_effect","dynamic_bic_gain")
  stopifnot(all(required %in% names(x)),length(state)>0L)
  if(!nrow(x))return(data.frame(priority=numeric(),reliability=numeric(),
    adjustment=numeric(),balance=numeric()))
  nodes <- data.table::rbindlist(lapply(paths,function(p)data.table::data.table(node=p)),idcol="path")
  nodes[,position:=seq_len(.N),by=path]
  nodes[,parent:=data.table::shift(node),by=path]
  edges <- nodes[!is.na(parent),.(parent,arm=node,path,begin=position)]
  descendants <- unique(merge(edges,nodes[,.(path,position,node)],by="path",allow.cartesian=TRUE)[
     position>=begin,.(parent,arm,node)])
  sizes <- data.table::data.table(node=state)[,.(size=.N),by=node]
  sides <- merge(descendants,sizes,by="node")[,.(count=sum(size)),by=.(parent,arm)]
  sides[,fraction:=count/sum(count),by=parent]
  key <- match(paste(x$event_node,x$child,sep=":"),paste(sides$parent,sides$arm,sep=":"))
  b <- sqrt(pmin(sides$fraction[key],1-sides$fraction[key]))
  d <- x$sibling_contrast
  se <- rep.int(NA_real_,length(d))
  if("theta_measurement_se"%in%names(x)) se <- x$theta_measurement_se
  ok <- is.finite(se) & se>=0
  variance <- ifelse(ok,se^2,0)
  span2 <- pmin(variance,d^2)
  precision <- rep.int(1,length(d))
  if(use_precision)precision <- ifelse(variance>0,d^2/(d^2+variance),1)
  discrepancy <- x$dynamic_effect-d
  gain <- -expm1(-pmax(0,x$dynamic_bic_gain)/2)
  if(!use_gain)gain[] <- 1
  index <- use_profile & is.finite(discrepancy) & is.finite(gain) & is.finite(span2) & span2>0
  delta <- numeric(length(d))
  delta[index] <- gain[index]*discrepancy[index]*span2[index]/(span2[index]+discrepancy[index]^2)
  score <- b*precision*(d+delta)
  score[!x$evaluable | !is.finite(d)] <- NA_real_
  data.frame(priority=score,reliability=precision,adjustment=delta,balance=b)
}
