setwd("C:/Users/mdur057/OneDrive - The University of Auckland/Documents/Thesis writting/Photogrametry")
SRW <- read.csv("SRW_data_BC.csv")
SRW$Rep.class[SRW$Rep.class == "Lactating"] <- "Cow"
wm <- seq(5, 85, 5); wa <- seq(5, 95, 5)
for (w in wa) SRW[[paste0("rel", w)]] <- SRW[[paste0("Width.", w, ".proc.m")]] / SRW$Total.length.m
HW <- c(0.87, 0.94, 0.95, 0.90, 0.85, 0.87, 0.90, 0.96, 1.01, 1.05, 1.09, 1.14, 1.21, 1.32, 1.48, 1.72, 1.93)
D <- SRW[!is.na(SRW$Total.length.m), ]; n <- nrow(D)
vol <- function(W, L) {            # W: n x 21 widths at 0..100%, heights = W * HR
  H <- W * matrix(c(0, HW, NA, NA, 0), n, 21, byrow = TRUE)
  H[, 19] <- H[, 18] - H[, 18] / 3; H[, 20] <- H[, 18] - 2 * H[, 18] / 3
  a <- W[, 1:20]; b <- W[, 2:21]; c <- H[, 1:20]; d <- H[, 2:21]
  seg <- pi / 4 * (a * c + (a * (d - c) + c * (b - a)) / 2 + (b - a) * (d - c) / 3)
  rowSums(seg) * L * 0.05
}
bci <- function(V, L) { e <- exp(-4.115 + 3.016 * log(L)); (V - e) / e }
mkW <- function(Wm) { W <- cbind(0, Wm, Wm[, 17] - Wm[, 17] / 3, Wm[, 17] - 2 * Wm[, 17] / 3, 0); W }
# check: unperturbed BCI reproduces stored column
W0 <- mkW(as.matrix(D[, paste0("Width.", wm, ".proc.m")]))
b0 <- bci(vol(W0, D$Total.length.m), D$Total.length.m)
cat("max |recalc - stored BCI| =", max(abs(b0 - D$Body.Condition), na.rm = TRUE), "\n")
covw <- c(0.021067, 0.0231, 0.031213)[D$Width.measurability]
covl <- c(0.0030350, 0.0037933, 0.006783)[D$Length.measurability]
boot <- 1000; set.seed(123); B <- matrix(NA, n, boot)
for (f in 1:boot) {
  L1 <- D$Total.length.m + sample(c(-1, 1), n, TRUE) * rnorm(n, 0.023331375, 0.224456151)
  Wn <- sapply(wa, function(w) D[[paste0("rel", w)]] * L1)
  L2 <- rnorm(n, L1, L1 * covl)
  W2 <- sapply(seq_along(wm), function(k) rnorm(n, Wn[, k], Wn[, k] * covw))
  B[, f] <- bci(vol(mkW(W2), L2), L2)
}
sdi <- apply(B, 1, sd, na.rm = TRUE); mi <- rowMeans(B, na.rm = TRUE)
ok <- !is.na(b0) & !is.na(sdi)
cat("n whales =", sum(ok), "\n")
cat("mean per-individual SD of BCI =", round(mean(sdi[ok]), 4), "\n")
cat("median per-individual SD of BCI =", round(median(sdi[ok]), 4), "\n")
cat("mean |bootstrap mean - real BCI| =", round(mean(abs(mi[ok] - b0[ok])), 4), "\n")
cv <- sdi[ok] / abs(mi[ok])
cat("per-individual CV of BCI: mean =", round(100 * mean(cv), 1), "% median =", round(100 * median(cv), 1), "%\n")
cat("range of real BCI:", round(range(b0[ok]), 3), " SD among whales:", round(sd(b0[ok]), 3), "\n")
# CV of body volume (relative to volume, not BCI)
