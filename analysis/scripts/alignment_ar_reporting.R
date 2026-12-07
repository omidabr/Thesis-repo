# Report every accepted grid component without changing the pooled AR criterion or inversion grid.
# Finite crossing endpoints use the same interpolation convention as the existing engine.
alignment_ar_components <- function(P, gamma=0, level=.95) {
  h <- (P$cb-gamma)^2 - qt(1-(1-level)/2,P$G-1)^2*P$vb
  ok <- is.finite(h) & h <= 0
  if (!any(ok)) return(data.frame(component=integer(),lo=numeric(),hi=numeric(),left_grid_edge=logical(),right_grid_edge=logical()))
  ids <- which(ok); groups <- split(ids,cumsum(c(TRUE,diff(ids)>1)))
  cross <- function(j,k) P$grid[j]+(P$grid[k]-P$grid[j])*(-h[j])/(h[k]-h[j])
  do.call(rbind,lapply(seq_along(groups),function(i) {
    j<-min(groups[[i]]);k<-max(groups[[i]])
    data.frame(component=i,lo=if(j==1) P$grid[j] else cross(j-1,j),hi=if(k==length(ok)) P$grid[k] else cross(k,k+1),left_grid_edge=j==1,right_grid_edge=k==length(ok))
  }))
}
alignment_ar_report <- function(P, gamma=0, level=.95) {
  c <- alignment_ar_components(P,gamma,level)
  dg <- if (exists("ar_digits", mode = "function")) ar_digits() else 1; nf <- paste0("%.", dg, "f")   # v6.30: printed decimals depend on the treatment's units (1 for ln PTR, 2 for PTR in levels)
  fmt <- function(i) sprintf("[%s, %s]",if(c$left_grid_edge[i]) paste0("grid edge ",format(c$lo[i],scientific=FALSE)) else sprintf(nf,c$lo[i]),if(c$right_grid_edge[i]) paste0("grid edge ",format(c$hi[i],scientific=FALSE)) else sprintf(nf,c$hi[i]))
  out <- if(nrow(c)) paste(vapply(seq_len(nrow(c)),fmt,character(1)),collapse=" U ") else "empty on searched grid"
  if(any(c$left_grid_edge|c$right_grid_edge)) out<-paste0(out,"; tails beyond grid not determined")
  z<-which(P$grid==0);stopifnot(length(z)==1)
  list(components=c,AR=out,zero_in_set=is.finite(P$vb[z]) && (P$cb[z]-gamma)^2<=qt(1-(1-level)/2,P$G-1)^2*P$vb[z])
}

# Numeric endpoints are retained for older plots; membership and printed sets use components.
ar_set <- function(P, gamma=0, level=.95) {
  r <- alignment_ar_report(P,gamma,level); c <- r$components
  edge <- nrow(c)>0 && any(c$left_grid_edge|c$right_grid_edge)
  a <- if(!nrow(c)) c(lo=NA_real_,hi=NA_real_,bounded=1) else
    c(lo=if(edge) -Inf else min(c$lo),hi=if(edge) Inf else max(c$hi),bounded=as.numeric(!edge))
  attr(a,"components") <- c; attr(a,"zero_in_set") <- r$zero_in_set; attr(a,"AR_text") <- r$AR
  a
}
fmt_ar <- function(x) {
  txt <- attr(x,"AR_text"); if(!is.null(txt)) return(txt)
  nf <- paste0("%.", if (exists("ar_digits", mode = "function")) ar_digits() else 1, "f")
  if(x["bounded"]==0) "unbounded (components not saved)" else if(is.na(x["lo"])) "empty" else sprintf(paste0("[", nf, ", ", nf, "]"),x["lo"],x["hi"])
}
ar_contains_zero <- function(x) {
  z <- attr(x,"zero_in_set"); if(!is.null(z)) return(z)
  if(x["bounded"]==0) return(NA) # A hull alone cannot determine membership.
  !is.na(x["lo"]) && x["lo"]<=0 && x["hi"]>=0
}

# v6.30: exact inversion of the pooled AR test, used only to CHECK the grid inversion. After Rubin pooling, c(b) = mean_k c_k(b) is linear in b and V(b) = mean_k U_k(b) + (1 + 1/K) var_k c_k(b) is quadratic in b (one-way clustering, no eigenvalue repair), so
# h(b) = (c(b) - gamma)^2 - t^2 V(b) is an exact quadratic and {h <= 0} is available in closed form: a bounded interval, empty, a whole line, or two unbounded rays (disconnected). The quadratic is recovered from three grid points and
# validated on all the others; end points are the roots. Returns the components (lo/hi may be -Inf/Inf) and the largest departure of h from its quadratic fit (relative), which must be ~0 for the check to be valid.
ar_exact <- function(P, gamma = 0, level = .95) {
  q2 <- qt(1 - (1 - level) / 2, P$G - 1)^2; g <- P$grid; h <- (P$cb - gamma)^2 - q2 * P$vb; fin <- which(is.finite(h) & abs(g) <= 50)
  idx <- fin[round(seq(1, length(fin), length.out = 7))]; i3 <- idx[c(2, 4, 6)]
  M <- cbind(g[i3]^2, g[i3], 1); co <- solve(M, h[i3]); A <- co[1]; B <- co[2]; C <- co[3]
  fit <- A * g[fin]^2 + B * g[fin] + C; dev <- max(abs(h[fin] - fit)) / max(abs(h[fin]), 1e-300)
  tol <- 1e-12 * max(abs(c(A, B, C)))
  comp <- if (abs(A) <= tol) { if (abs(B) <= tol) { if (C <= 0) data.frame(lo = -Inf, hi = Inf) else data.frame(lo = numeric(), hi = numeric()) } else { r <- -C / B; if (B > 0) data.frame(lo = -Inf, hi = r) else data.frame(lo = r, hi = Inf) } } else {
    disc <- B^2 - 4 * A * C
    if (disc < 0) { if (A > 0) data.frame(lo = numeric(), hi = numeric()) else data.frame(lo = -Inf, hi = Inf) } else { r <- sort(c((-B - sqrt(disc)) / (2 * A), (-B + sqrt(disc)) / (2 * A))); if (A > 0) data.frame(lo = r[1], hi = r[2]) else data.frame(lo = c(-Inf, r[2]), hi = c(r[1], Inf)) } }
  list(components = comp, A = A, B = B, C = C, quad_dev = dev, bounded = nrow(comp) == 0 || all(is.finite(unlist(comp))))
}
# Compare the grid components with the exact ones: for every exact finite end point the grid end point (interpolated) must agree to within `tol` (default: one grid step at that location); an exact infinite end point must show up as a grid edge.
ar_grid_vs_exact <- function(P, gamma = 0, level = .95) {
  E <- ar_exact(P, gamma, level); Gc <- alignment_ar_components(P, gamma, level); ex <- E$components
  step_at <- function(x) { i <- which.min(abs(P$grid - x)); max(abs(diff(P$grid[max(1, i - 1):min(length(P$grid), i + 1)]))) }
  if (nrow(ex) == 0 && nrow(Gc) == 0) return(list(agree = TRUE, max_abs_diff = 0, detail = "empty set on both", exact = E, grid = Gc))
  if (nrow(ex) != nrow(Gc)) return(list(agree = FALSE, max_abs_diff = NA_real_, detail = sprintf("grid finds %d component(s), exact inversion %d", nrow(Gc), nrow(ex)), exact = E, grid = Gc))
  d <- c(); ok <- TRUE
  for (i in seq_len(nrow(ex))) for (side in c("lo", "hi")) {
    e <- ex[[side]][i]; gr <- Gc[[side]][i]; edge <- Gc[[paste0(if (side == "lo") "left" else "right", "_grid_edge")]][i]
    if (is.infinite(e)) { if (!edge) ok <- FALSE } else { if (edge) ok <- FALSE else { dd <- abs(e - gr); d <- c(d, dd); if (dd > 2 * step_at(e) + 1e-9) ok <- FALSE } } }
  list(agree = ok, max_abs_diff = if (length(d)) max(d) else 0, detail = if (ok) "grid end points agree with the exact roots (infinite ends are grid edges)" else "DISAGREEMENT between grid and exact inversion", exact = E, grid = Gc)
}
