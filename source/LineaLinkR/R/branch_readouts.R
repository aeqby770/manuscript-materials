# Center the donor effects using their shared windows. The linear system
# has one row per donor. A disconnected panel has no common intercept.
.remove_sample_offsets <- function(blocks,locations,n_pairs) {
  S <- blocks[seq.int(n_pairs+1L,nrow(blocks),by=n_pairs+1L),,drop=FALSE]
  good <- which(colSums(S)>0)
  rows <- which(rowSums(S)>0)
  empty <- rep(NA_real_,n_pairs)
  if(length(good)<3L)return(empty)
  V <- S[rows,good,drop=FALSE]
  den <- colSums(V)
  A <- diag(rowSums(V),nrow=nrow(V))-tcrossprod(sweep(V,2,sqrt(den),"/"))+1/nrow(V)
  if(qr(A)$rank<nrow(V))return(empty)
  C <- solve(A)
  vapply(seq_len(n_pairs),function(k) {
    Y <- blocks[(rows-1L)*(n_pairs+1L)+k,good,drop=FALSE]
    level <- colSums(Y)/den
    beta <- C%*%(rowSums(Y)-as.vector(V%*%level))
    fitted <- level-as.vector(crossprod(beta,V))/den
    if(diff(range(fitted))<=1e-10)return(NA_real_)
    locations[good[which.max(fitted)]]
  },numeric(1))
}

# Donor-balanced continuous profiles for nominated single-gene LR pairs.
LocateBranchPulse <- function(ligand, receptor, time, membership, sender, receiver, sample,
                              breaks, adjusted, min_n_eff=5, min_pct=NULL, block_size=128L, hill_scale=NULL) {
  if(is.null(min_pct))min_pct <- if(is.null(hill_scale)) .05 else 0
  ligand <- as.matrix(ligand)
  receptor <- as.matrix(receptor)
  n <- length(time)
  stopifnot(all(is.na(adjusted) | is.finite(adjusted)),all(is.na(adjusted) | (adjusted>=min(breaks) & adjusted<=max(breaks))),
            identical(dim(ligand),dim(receptor)), nrow(ligand)>0L, ncol(ligand)==n,
            length(membership)==n, length(sender)==n, length(receiver)==n, length(sample)==n,
            length(adjusted)==nrow(ligand),is.numeric(adjusted),all(is.finite(ligand)),all(is.finite(receptor)),all(ligand>=0),all(receptor>=0),
            !anyNA(sample), is.logical(sender),is.logical(receiver),!anyNA(sender),!anyNA(receiver),
            all(is.finite(time)),all(is.finite(membership)),all(membership>=0),length(breaks)>=4L,
            all(is.finite(breaks)),all(diff(breaks)>0),is.finite(min_n_eff),min_n_eff>0,min_pct>=0,min_pct<=1,is.finite(block_size),block_size>=1L)
  clock <- stats::approx(breaks,seq_along(breaks)-1,time,rule=2)$y
  mid <- (head(breaks,-1)+tail(breaks,-1))/2
  active <- (sender | receiver) & membership>0
  grid <- sort(unique(time[active & time>=min(mid) & time<=max(mid)]))
  blank <- data.frame(peak=rep(NA_real_,nrow(ligand)),direct=NA_real_,adjusted=adjusted,
                      continuous=NA_real_,lower=NA_real_,upper=NA_real_,n_centers=0L,n_samples=0L)
  scaled <- !is.null(hill_scale)
  if(scaled) {
    stopifnot(length(hill_scale)==1L,is.finite(hill_scale),hill_scale>0)
    blank$standardized <- blank$bin_standardized <- blank$kernel_mean <- blank$supporting_donors <- NA_real_
  }
  idx <- seq_along(mid)
  incidence <- outer(findInterval(time,breaks,all.inside=TRUE),idx,"==")*membership
  bins <- function(y,flag){
    v <- incidence*flag
    mass <- colSums(v)
    support <- mass^2 >= min_n_eff*colSums(v^2) & mass>0
    v <- sweep(v,2,pmax(mass,.Machine$double.eps),"/")
    mu <- y%*%v
    mu[(y>0)%*%v<min_pct] <- 0
    list(support=support,mu=mu)
  }
  a <- bins(ligand,sender)
  b <- bins(receptor,receiver)
  ok <- which(a$support & b$support)
  if (length(ok)<3L) return(blank)
  direct <- sqrt(a$mu[,ok,drop=FALSE]*b$mu[,ok,drop=FALSE])
  blank$direct <- mid[ok][max.col(direct,ties.method="first")]
  blank$direct[matrixStats::rowMaxs(direct)-matrixStats::rowMins(direct)<=1e-10] <- NA_real_
  if(length(grid)<3L)return(blank)
  position <- stats::approx(breaks,seq_along(breaks)-1,grid)$y
  groups <- split(which(active),as.character(sample[active]))
  # One original grid interval on each side. A triangular kernel is the
  # expected co-membership of two cells under a common uniform shift of bin edges.
  calc <- function(jj,discrete=FALSE) {
    blocks <- lapply(groups,function(i) {
      w <- if(discrete) incidence[i,jj,drop=FALSE] else pmax(1-abs(outer(clock[i],position[jj],"-")),0)*membership[i]
      means <- function(signal, use) {
        v <- w*use[i]
        den <- colSums(v)
        eff <- den^2/pmax(colSums(v^2),.Machine$double.eps)
        v <- sweep(v,2,pmax(den,.Machine$double.eps),"/")
        z <- signal[,i,drop=FALSE]
        val <- z%*%v
        val[(z>0)%*%v < min_pct] <- 0
        list(eff=eff,mean=val)
      }
      a <- means(ligand,sender)
      b <- means(receptor,receiver)
      both <- pmin(a$eff,b$eff)
      support <- as.numeric(both>=min_n_eff)
      v <- sqrt(a$mean*b$mean)
      if(scaled)v <- log1p(v/hill_scale)
      rbind(sweep(v,2,support,"*"),support)
    })
    do.call(rbind,blocks)
  }
  stack <- do.call(cbind,lapply(split(seq_along(grid),ceiling(seq_along(grid)/block_size)),calc))
  profiles <- rowsum(stack,rep(seq_len(nrow(ligand)+1L),length(groups)),reorder=FALSE)
  if(scaled) {
    blank$bin_standardized <- .remove_sample_offsets(calc(idx,TRUE),mid,nrow(ligand))
    blank$standardized <- .remove_sample_offsets(stack,grid,nrow(ligand))
  }
  count <- profiles[nrow(profiles),]
  keep <- which(count>0)
  if(length(keep)<3L)return(blank)
  prof <- sweep(profiles[-nrow(profiles),keep,drop=FALSE],2,count[keep],"/")
  k <- max.col(prof,ties.method="first")
  blank$n_centers <- length(keep)
  blank$n_samples <- count[keep[k]]
  blank$continuous <- grid[keep[k]]
  blank$continuous[matrixStats::rowMaxs(prof)-matrixStats::rowMins(prof)<=1e-10] <- NA_real_
  if(scaled) {
    blank$peak <- blank$kernel_mean <- blank$continuous
    blank$supporting_donors <- ifelse(is.finite(blank$peak),blank$n_samples,NA_real_)
    lower <- grid[keep[pmax(1L,k-1L)]]
    upper <- grid[keep[pmin(length(keep),k+1L)]]
    blank$lower <- ifelse(is.finite(blank$peak),lower,NA_real_)
    blank$upper <- ifelse(is.finite(blank$peak),upper,NA_real_)
    return(blank)
  }
  # All three locations are estimates of the same target. Missing support
  # stays missing; the interval records estimator spread, not sampling error.
  observed <- cbind(blank$direct,blank$adjusted,blank$continuous)
  blank$peak <- matrixStats::rowMedians(observed)
  blank$lower <- matrixStats::rowMins(observed)
  blank$upper <- matrixStats::rowMaxs(observed)
  blank
}

# Map both sides of a contrast by their shared cell identities, without
# consulting LR scores, relative direction, generating branches or outcomes.
MatchReceiverContrast <- function(reference, comparison, queries, alternatives) {
  stopifnot(length(reference)>0L,!is.null(names(reference)),!is.null(names(comparison)),
            !anyNA(names(reference)),!anyNA(names(comparison)),!anyDuplicated(names(reference)),
            !anyDuplicated(names(comparison)), setequal(names(reference),names(comparison)),
            !anyNA(reference),!anyNA(comparison),all(c("child","sister")%in%names(queries)),
            all(c("child","sister")%in%names(alternatives)))
  a <- as.character(reference)
  b <- as.character(comparison[names(reference)])
  tab <- table(a,b)
  jac <- tab/(outer(rowSums(tab),colSums(tab),"+")-tab)
  index <- function(q,levels) {
    i <- match(as.character(q$child),levels)
    j <- match(as.character(q$sister),levels)
    stopifnot(!anyNA(i),!anyNA(j),all(i!=j))
    list(focal=i,peer=j)
  }
  u <- index(queries,rownames(jac))
  v <- index(alternatives,colnames(jac))
  n <- nrow(queries)
  blank <- data.frame(match_index=rep(NA_integer_,n),focal_jaccard=numeric(n),
                      sister_jaccard=numeric(n),joint_jaccard=numeric(n),ties=integer(n))
  if(!nrow(alternatives) || !n)return(blank)
  f <- jac[u$focal,v$focal,drop=FALSE]
  s <- jac[u$peer,v$peer,drop=FALSE]
  weak <- pmin(f,s)
  best <- matrixStats::rowMaxs(weak)
  tied <- weak==best
  combined <- f+s
  combined[!tied] <- -Inf
  winners <- combined==matrixStats::rowMaxs(combined)
  rows <- which(best>0)
  k <- max.col(1*winners,ties.method="first")
  blank$joint_jaccard <- best
  blank$match_index[rows] <- k[rows]
  blank$focal_jaccard[rows] <- f[cbind(rows,k[rows])]
  blank$sister_jaccard[rows] <- s[cbind(rows,k[rows])]
  blank$ties[rows] <- rowSums(winners)[rows]
  blank
}
