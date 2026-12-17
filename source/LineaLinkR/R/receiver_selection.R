# Retain an experimentally supplied root.
ConsensusRoot <- function(state, paths, start, detected, sample, min_cells = 5L) {
  if (length(state) != length(detected) || length(sample) != length(state) ||
      anyNA(state) || any(!is.finite(detected)) || length(start) != 1L ||
      !start %in% seq_along(state)) stop("Incompatible root inputs.")
  original <- state[start]
  ends <- unique(c(original, unlist(lapply(paths, tail, n = 1L))))
  info <- data.table::data.table(node = state, block = as.character(sample), n_detected = as.numeric(detected))
  info <- info[!is.na(block) & nzchar(block)]
  # Ranks give each donor the same scale, independently of library complexity.
  info[, depth_rank := (data.table::frank(n_detected, ties.method = "average") - 0.5) / .N, by = block]
  counts <- info[node %in% ends, .(cells = .N, potency = stats::median(depth_rank)), by = .(node, block)]
  support <- counts[cells >= min_cells]
  delta <- merge(support, support[node == original, .(block, base = potency)], by = "block")
  if (!nrow(delta))
    return(list(root=original, initial=original, n_blocks=data.table::uniqueN(info$block),
                changed=FALSE, support=as.data.frame(counts),
                comparison=data.frame(node=integer(),paired=integer(),weakest=numeric(),typical=numeric())))
  evidence <- delta[, .(paired = .N, weakest = min(potency-base), typical = stats::median(potency-base)), by = node]
  selected <- original
  block_n <- data.table::uniqueN(info$block)
  valid <- evidence[paired == block_n & paired >= 2L & weakest > 0]
  if (nrow(valid)) {
    data.table::setorder(valid, -weakest, -typical, node)
    selected <- valid$node[1L]
  }
  list(root = selected, initial = original, n_blocks = block_n,
       changed = selected != original, support = as.data.frame(counts),
       comparison = as.data.frame(evidence))
}

# A bounded signed-program overlap, computed without ligand or receptor genes.
# Opposite changes occupy disjoint coordinates. The reliability term saturates.
SisterSimilarity <- function(delta, child_n, parent_n, min_cells = 5, method = c("balanced","overlap")) {
  method <- match.arg(method)
  delta <- as.matrix(delta)
  if (nrow(delta) != length(child_n) || length(parent_n)!=1L)
    stop("One size per daughter and one parent size are required.")
  z <- cbind(pmax(delta,0),pmax(-delta,0))
  ij <- data.table::CJ(i=seq_len(nrow(z)),j=seq_len(nrow(z)))
  shared <- rowSums(pmin(z[ij$i,,drop=FALSE],z[ij$j,,drop=FALSE])^2)
  aligned <- rowSums(z[ij$i,,drop=FALSE]*z[ij$j,,drop=FALSE])
  n <- 1/(1/child_n[ij$i]+1/child_n[ij$j]+2/parent_n)
  total <- rowSums(z^2)
  denom <- total[ij$i]+total[ij$j]
  similarity <- switch(method, overlap=shared*n,
    balanced=2*aligned/pmax(denom,.Machine$double.eps) * n/(n+min_cells/4))
  similarity[!is.finite(n) | n<=0] <- NA_real_
  matrix(similarity,nrow=nrow(z),byrow=TRUE)
}

# Mid-distribution of the best of m distinct opportunities, conditional on
# the finite scores in the panel.
RankLROpportunities <- function(effect, candidate, opportunity = seq_along(effect),
                                partner = NULL, estimand = c("branch", "source")) {
  estimand <- match.arg(estimand)
  ligand_panel <- !is.null(partner)
  if (!is.numeric(effect) || length(candidate)!=length(effect) ||
      length(opportunity)!=length(effect) || anyNA(candidate) || anyNA(opportunity))
    stop("Supply one candidate and opportunity identifier per numeric effect.")
  if (is.null(partner)) partner <- rep.int("single",length(effect))
  if (length(partner)!=length(effect) || anyNA(partner)) stop("Missing receptor identifier.")
  ids <- unique(as.character(candidate))
  out <- data.table::data.table(candidate=ids,maximum=NA_real_,opportunities=0L,
                               partners=0L,panel_size=0L,priority=NA_real_,rank=NA_integer_)
  if (!any(is.finite(effect))) return(as.data.frame(out))
  obs <- data.table::data.table(id=as.character(candidate),receptor=as.character(partner),
                               unit=as.character(opportunity),raw=effect)
  # Collapse duplicate database entries and reciprocal views of one contrast.
  obs <- obs[is.finite(raw),.(raw=max(raw)),by=.(id,receptor,unit)]
  totals <- obs[,.(maximum=max(raw),m=.N),by=.(id,receptor)]
  ranks <- sort(obs$raw)
  upper <- findInterval(totals$maximum,ranks)
  lower <- findInterval(totals$maximum,ranks,left.open=TRUE)
  scale <- lchoose(nrow(obs),totals$m)
  totals[,adjusted := (exp(lchoose(upper,m)-scale)+exp(lchoose(lower,m)-scale))/2]
  # A single strong receptor or a set of concordant receptors can
  # support a ligand. Equal tails share the largest admissible index.
  totals[, tail_order := data.table::frank(-adjusted,ties.method="max"),by=id]
  by_id <- totals[,.(best=max(maximum),n=sum(m),nr=.N,
                     u=1-min(.N*(1-adjusted)/tail_order)),by=id]
  if (ligand_panel && estimand=="branch") {
    # Compare ligands with the same receptor count and structural coverage.
    # One unit of uniform reference mass preserves the ordering of sparse strata.
    by_id[obs[,.(scopes=data.table::uniqueN(unit)),by=id],on="id",scopes:=i.scopes]
    by_id[,u:=(data.table::frank(u,ties.method="average")-1+u)/.N,by=.(nr,scopes)]
  }
  if (estimand=="source") {
    stopifnot(all(totals$m==1L))
    by_id[totals[,.(score=mean(adjusted)),by=id],on="id",u:=i.score]
  }
  out[,panel_size:=nrow(obs)]
  out[by_id,on=.(candidate=id),":="(maximum=i.best,opportunities=i.n,partners=i.nr,priority=i.u)]
  out[,rank:=as.integer(data.table::frank(-priority,ties.method="min",na.last="keep"))]
  as.data.frame(out)
}

# A shared direction from one terminal population to the other ends of an RNA tree.
InferForkOrigin <- function(embedding, state, endpoints, sample=NULL) {
  x <- as.matrix(embedding)
  n <- nrow(x)
  tips <- sort(unique(as.integer(endpoints)))
  if (!length(tips) || !n || !ncol(x) || n!=length(state) ||
      anyNA(state) || any(!is.finite(x)) || !all(tips %in% state))
    stop("Supply endpoint labels and one finite, non-LR embedding row per cell.")
  if (is.null(sample)) sample <- rep.int(1L,n)
  if (length(sample)!=n || anyNA(sample)) stop("Incomplete sample identifiers.")
  tip <- match(state,tips)
  keep <- which(!is.na(tip))
  block <- interaction(tip[keep],sample[keep],drop=TRUE)
  av <- rowsum(x[keep,,drop=FALSE],block)/as.numeric(table(block))
  ix <- tip[keep][match(levels(block),as.character(block))]
  centers <- rowsum(av,ix)/tabulate(ix,nbins=length(tips))
  # For each endpoint the squared resultant of unit chords is a monotone
  # function of their mean pairwise cosine. Endpoints have equal weight.
  similarity <- vapply(seq_along(tips),function(i) {
    chord <- sweep(centers[-i,,drop=FALSE],2L,centers[i,],"-")
    m <- nrow(chord)
    if(m<2L)return(0)
    unit <- chord/pmax(sqrt(rowSums(chord^2)),.Machine$double.eps)
    (sum(colSums(unit)^2)-m)/(m*(m-1))
  },numeric(1))
  selected <- which.max(similarity)
  members <- which(tip==selected)
  err <- rowSums(sweep(x[members,,drop=FALSE],2L,centers[selected,],"-")^2)
  list(start_cell=members[which.min(err)],endpoint=tips[selected],
       evidence=data.frame(node=tips,agreement=similarity,blocks=tabulate(ix,nbins=length(tips))),
       resolved=length(tips)>2L && sum(similarity==max(similarity))==1L)
}

# Endpoints nominate populations, not arbitrary cells on an extreme quantile.
SharedRNAOrigin <- function(embedding, knn_conn, sample=NULL, detected=NULL,
                            resolutions=c(10L,15L,20L), n_neighbors=50L, seed=12345L) {
  coordinates <- as.matrix(embedding)
  n <- nrow(coordinates)
  stopifnot(length(resolutions)>0L,!anyDuplicated(resolutions),n>1L)
  if(is.null(sample)) sample <- rep.int(1L,n)
  if(is.null(detected)) detected <- rep.int(0,n)
  if(length(sample)!=n || length(detected)!=n || anyNA(sample) || any(!is.finite(detected)))
    stop("Provide one sample and a finite non-LR detection count for each cell.")
  score <- stats::ave(detected, sample, FUN=function(v)rank(v,ties.method="average")/length(v))
  origin <- which.max(as.numeric(knn_conn %*% score)/pmax(Matrix::rowSums(knn_conn),.Machine$double.eps))
  evidence <- lapply(resolutions,function(k) {
    graph <- RefineStateGraph(coordinates,knn_conn,origin,k=k,
       n_neighbors=n_neighbors,seed=seed,project_root=TRUE)
    state <- graph$labels
    edge <- graph$tree$edges
    degree <- tabulate(c(edge$from,edge$to),nbins=max(state))
    tips <- which(degree<=1L & graph$tree$components==graph$tree$components[state[origin]])
    a <- InferForkOrigin(coordinates,state,tips,sample)
    endpoint <- if(a$resolved) a$endpoint else state[graph$start_cell]
    list(pop=state==endpoint,summary=transform(a$evidence,resolution=k,
         selected=node==endpoint,directional=a$resolved))
  })
  votes <- Reduce("+",lapply(evidence,"[[","pop"))
  members <- which(votes==max(votes))
  z <- coordinates[members,,drop=FALSE]
  blocks <- factor(sample[members])
  center <- colMeans(rowsum(z,blocks)/as.numeric(table(blocks)))
  start <- members[which.min(rowSums(sweep(z,2L,center,"-")^2))]
  list(start_cell=start,votes=votes,initial=origin,
       endpoints=do.call(rbind,lapply(evidence,"[[","summary")))
}
