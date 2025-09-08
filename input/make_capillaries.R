set.seed(1)

nx <- 200; ny <- 200
target <- 0.02 * nx * ny  # 800

# Start with mostly random singletons
base_n <- round(0.2 * target)

M <- matrix(0L, ny, nx)
idx <- sample.int(nx*ny, base_n)
M[idx] <- 1L

# Helper: in-bounds + choose a free 4-neighbor
inb <- function(x,y) x>=1 && x<=nx && y>=1 && y<=ny
dirs <- rbind(c(1,0), c(-1,0), c(0,1), c(0,-1))

# Grow short segments off existing pixels until exact target
vcount <- sum(M)
while (vcount < target) {
  # pick an existing vessel as a "seed"
  v <- which(M==1L)
  i <- v[sample.int(length(v), 1)]
  x <- 1 + (i-1) %% nx
  y <- 1 + (i-1) %/% nx
  
  # random segment length 1–3
  L <- sample(1:3, 1)
  cx <- x; cy <- y
  for (k in 1:L) {
    d <- dirs[sample(1:4,1),]
    nx1 <- cx + d[1]; ny1 <- cy + d[2]
    if (!inb(nx1,ny1)) break
    if (M[ny1,nx1]==0L) {
      M[ny1,nx1] <- 1L; vcount <- vcount + 1L
      if (vcount >= target) break
    }
    cx <- nx1; cy <- ny1
  }
}

# If we overshoot (rare), trim random vessel pixels
if (sum(M) > target) {
  kill <- sample(which(M==1L), sum(M)-target)
  M[kill] <- 0L
}

cat("vessel pixels:", sum(M), "\n")

# Quick plot (black = vessel)
op <- par(mar=c(1,1,1,1))
image(t(apply(1L-M,2,rev)), asp=1, axes=FALSE, col=gray(seq(0,1,len=256)))
par(op)

# Extract coordinates (subtract 1 for zero-based indexing)
coords <- which(M==1L, arr.ind=TRUE)  # gives [row,col]
coords_out <- cbind(coords[,"col"]-1, coords[,"row"]-1)
setwd("~/projects/ABM_ploidy/")
# Save to file (tab separated, no header, no row names)
write.table(coords_out, file="input/capillaries.txt",
            sep="\t", row.names=FALSE, col.names=FALSE, quote=FALSE)


# M is the 200x200 binary mask (1=vessel, 0=tissue)


