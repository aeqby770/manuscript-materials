test_that("Jointly supported segments transfer signed evidence without using labels",{
  make <- function(state,val) list(cells=letters[1:6],celltypes=rep(1L,6),
    event_lineage_clusters=state,pair_gene_map=data.frame(pair_idx=1L),
    fork_contrasts=data.frame(source=1L,target=1L,pair_idx=1L,event_node=3L,child=1:2,
      sibling_children=c("2","1"),evaluable=TRUE,event_ranking_score=c(val,-val)))
  a <- make(c(1,1,2,2,3,3),.6)
  b <- make(c(1,1,2,2,3,3),.3)
  c <- make(c(2,2,1,1,3,3),-.6)
  z <- ConsensusForkEvidence(list(a,b,c),c(10,15,20))
  expect_equal(z$reference,15)
  expect_equal(z$events$consensus_score,c(.5,-.5))
  expect_equal(z$events$n_resolutions,c(3,3))
  b$fork_contrasts$evaluable[1L] <- FALSE
  expect_true(is.na(ConsensusForkEvidence(list(a,b,c),c(10,15,20),15)$events$consensus_score[1L]))
  b$fork_contrasts$sibling_children[1L] <- NA_character_
  masked <- ConsensusForkEvidence(list(a,b,c),c(10,15,20),15)
  expect_equal(nrow(masked$events),2L)
  expect_true(is.na(masked$events$consensus_score[1L]))
  expect_equal(masked$events$n_resolutions[1L],0L)
  b$cells[1L] <- "X"
  expect_error(ConsensusForkEvidence(list(a,b),c(10,15)))
})
test_that("Projection preserves row mass and the terminal population", {
 p <- matrix(c(.1,.9,.4,.6,.8,.2,.3,.7),4,byrow=TRUE)
 f <- diag(2)
 v <- BalanceLineageComposition(p,f,c(1,1,2,2))
 expect_equal(rowSums(v),rep(1,4),tolerance=1e-8)
 expect_equal(unname(rowsum(v,c(1,1,2,2))),matrix(1,2,2),tolerance=1e-8)
})
test_that("Rank calculation respects duplicated contrasts and shared segments",{
 out <- RankSupportedLigands(c(.5,-.5,.25),c("L","L","L"),c("R","R","R"),c(1,2,1),c(2,1,3),rep(1:3,each=8))
 expect_equal(out$opportunities,2)
 expect_equal(out$effective,1.6)
 f <- ReceiverFeatureRoles(c("a","b","c","d"),c("A","C"),c("B","c"))
 expect_equal(f$structure,c(FALSE,FALSE,FALSE,TRUE))
 expect_equal(f$reserved,c(FALSE,TRUE,FALSE,FALSE))
})

test_that("Same-date comparisons require a jointly supported split", {
 x <- list(cells=letters[1:6],event_lineage_clusters=c(1,1,1,2,2,2),event_lineage_paths=list(c(3L,1L),c(3L,2L)),
           fork_contrasts=data.frame(child=1:2,sibling_children=c("2","1")))
 attr(x$fork_contrasts,"event_units") <- list(units=list(list(children=1:2)))
 y <- x
 y$event_lineage_clusters <- c(1,2,1,2,1,2)
 dates <- setNames(rep(1:2,each=3),x$cells)
 pick <- ChooseReceiverScale(list(x,y),c(10,20),dates,min_cells=1L)
 expect_equal(pick$resolution,20)
 expect_equal(pick$scores$observed_groups,c(2,0))
})

test_that("Adaptive prediction preserves a diverse query and calibrates a collapsed one", {
  p <- matrix(c(.2,.8,.8,.2,.99,.01,.98,.02),nrow=4,byrow=TRUE)
  fit <- AdaptiveLineageComposition(p,diag(2),c(1,1,2,2),rep(10,4))
  expect_equal(fit$diagnostics$projected,c(FALSE,TRUE))
  expect_equal(rowSums(fit$prediction),rep(1,4),tolerance=1e-8)
  expect_equal(colMeans(fit$prediction[3:4,]),c(.5,.5),tolerance=1e-7)
  expect_true(all(is.finite(fit$prediction)))
})

test_that("Same-date support counts any two sisters, irrespective of node labels",{
 x <- list(cells=letters[1:6],event_lineage_clusters=rep(1:3,each=2L),event_lineage_paths=list(c(4L,1L),c(4L,2L),c(4L,3L)),
           fork_contrasts=data.frame(child=1:3,sibling_children=c("2","1","2")))
 attr(x$fork_contrasts,"event_units") <- list(units=list(list(children=1:3)))
 dates <- setNames(c(1,1,2,2,2,2),x$cells)
 pick <- ChooseReceiverScale(list(x,x),c(10,20),dates,min_cells=2L)
 expect_equal(pick$scores$observed_groups,c(1,1))
})
