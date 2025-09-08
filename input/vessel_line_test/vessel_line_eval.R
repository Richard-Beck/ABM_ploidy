cb_from_pO2_mM <- function(pO2_mmHg) 1.38384e-3 * pO2_mmHg   # mM

slide_to_model_units <- function(d_mm, R_cell_amol_s, K50_site_amol_site, D_mm2_s){
  list(
    Km_mM = (K50_site_amol_site / (d_mm^3)) * 1e-9,
    Vo_mM_day = (R_cell_amol_s   / (d_mm^3)) * 1e-9 * 86400,
    D_mm2_day = D_mm2_s * 86400
  )
}

# ---------- Run the mM/day PDE (uses your last alternating solver, just parameterized) ----------
run_pde_mM <- function(rho,L_mm, N, d_mm, D_mm2_day, Vo_mM_day, Km_mM,
                       pO2_mmHg = 40, D_n = 1e-9, Kcap_site = 1.0,
                       g_max = 0.2, d_max = 0.2, max_outer = 50, tol = 1e-9){
  c_b <- cb_from_pO2_mM(pO2_mmHg)
  
  # oxygen step with rho (cells/site) fixed
  oxy_step <- function(rho_site){
    grid <- ReacTran::setup.grid.1D(x.up=0, L=L_mm, N=N)
    DgO  <- ReacTran::setup.prop.1D(value=D_mm2_day, grid=grid)
    v0   <- ReacTran::setup.prop.1D(value=0, grid=grid)
    VF   <- ReacTran::setup.prop.1D(value=1, grid=grid)
    
    fO <- function(t=0, O, p, ...){
      Oc <- pmax(O,0)
      tr <- ReacTran::tran.1D(C=O, C.up=c_b, flux.down=0,
                              D=DgO, v=v0, VF=VF, dx=grid)$dC
      sink <- (Vo_mM_day * rho_site) * (Oc/(Km_mM + Oc))
      list(tr - sink)
    }
    ss <- rootSolve::steady.1D(y=rep(c_b, N), func=fO, nspec=1,
                               positive=TRUE, atol=tol, rtol=tol, ctol=tol)
    as.numeric(ss$y)
  }
  

  O   <- rep(cb_from_pO2_mM(pO2_mmHg), N)
  O_new  <- oxy_step(rho)
  O <- O_new
  
  # flux: integrate sink (mM/day) over x (mm) → mM·mm/day
  dx <- L_mm/N
  J_area_mMmm_day <- sum((Vo_mM_day * rho) * (O/(Km_mM + O))) * dx
  # convert to amol/site/s to compare with ABM “site flux”
  F_site_amol_s <- J_area_mMmm_day * (d_mm^2) * 1e9 / 86400
  
  list(x=seq(dx/2, L_mm-dx/2, by=dx), O=O, rho=rho,
       flux_area_mMmm_day=J_area_mMmm_day,
       flux_site_amol_s=F_site_amol_s,
       c_b_mM = c_b, Km_mM=Km_mM, Vo_mM_day=Vo_mM_day)
}




setwd("~/projects/ABM_ploidy/")
times <- seq(200,700,10)
df2 <- do.call(rbind,lapply(times,function(tt){
  dx <- 0.02
  xk <- data.table::fread(paste0("data/run_70/karyotypes/",tt,".csv"),select = 1:3)
  xo <- data.table::fread(paste0("data/run_70/oxygen/",tt,".csv"))
  x <- 50:99
  cc <- sapply(x,function(xi) sum(xk$V2==xi))/100
  o2 <- rowMeans(xo[51:100,])
  x <- (x-49)*dx#+dx/2
  
  df2 <- data.frame(x=rep(x,2),val=c(o2,cc),
                    species=c(rep("oxygen",length(o2)),
                              rep("cells",length(cc))),
                    id="hybrid",
                    tt=tt)
  
}))

df2 <- aggregate(list(val=df2$val),by=list(x=df2$x,species=df2$species,id=df2$id),mean)

# ---------- Example: your numbers ----------
d   <- 0.02
par <- slide_to_model_units(d_mm=d, R_cell_amol_s=12.5, K50_site_amol_site=50, D_mm2_s=0.001)
res <- run_pde_mM(rho=df2$val[df2$species=="cells"],L_mm=1, N=50, d_mm=d,g_max = 2,d_max = 2,
                  D_mm2_day=par$D_mm2_day, Vo_mM_day=par$Vo_mM_day, Km_mM=par$Km_mM,
                  pO2_mmHg=40, D_n=1e-6, Kcap_site=1.0)

df1 <- data.frame(x=rep(res$x,2),val=c(res$O,res$rho),
                  species=c(rep("oxygen",length(res$O)),
                            rep("cells",length(res$rho))),
                  id="PDE")


dfA <- rbind(df1,df2[,colnames(df1)])




times <- seq(200,700,10)
df2 <- do.call(rbind,lapply(times,function(tt){
  dx <- 0.02
  xk <- data.table::fread(paste0("data/run_69/karyotypes/",tt,".csv"),select = 1:3)
  xo <- data.table::fread(paste0("data/run_69/oxygen/",tt,".csv"))
  x <- 50:99
  cc <- sapply(x,function(xi) sum(xk$V2==xi))/100
  o2 <- rowMeans(xo[51:100,])
  x <- (x-49)*dx#+dx/2
  
  df2 <- data.frame(x=rep(x,2),val=c(o2,cc),
                    species=c(rep("oxygen",length(o2)),
                              rep("cells",length(cc))),
                    id="hybrid",
                    tt=tt)
  
}))

df2 <- aggregate(list(val=df2$val),by=list(x=df2$x,species=df2$species,id=df2$id),mean)

# ---------- Example: your numbers ----------
d   <- 0.02
par <- slide_to_model_units(d_mm=d, R_cell_amol_s=12.5, K50_site_amol_site=50, D_mm2_s=0.001)
res <- run_pde_mM(rho=df2$val[df2$species=="cells"],L_mm=1, N=50, d_mm=d,g_max = 2,d_max = 2,
                  D_mm2_day=par$D_mm2_day, Vo_mM_day=par$Vo_mM_day, Km_mM=par$Km_mM,
                  pO2_mmHg=40, D_n=1e-6, Kcap_site=1.0)

df1 <- data.frame(x=rep(res$x,2),val=c(res$O,res$rho),
                  species=c(rep("oxygen",length(res$O)),
                            rep("cells",length(res$rho))),
                  id="PDE")


dfB <- rbind(df1,df2[,colnames(df1)])

lut <- c('cells'="mean cells\nper site",'oxygen'="oxygen (mM)")

dfA$cond <- "homogoeneous\ntissue"
dfB$cond <- "heterogeneous\ntissue"

df <- rbind(dfA,dfB)
df$species <- lut[df$species]

p <- ggplot(df,aes(x=x,y=val,color=id))+
  facet_grid(rows=vars(species),cols=vars(cond),scales="free")+
  geom_line()+
  scale_x_continuous("distance from vessel (mm)")+
  scale_y_continuous("")+
  scale_color_discrete("",labels=c("Hybrid ABM","1D PDE"))+
  theme_classic(base_size=12)
p
ggsave("data/R01_figures/unitstests.png",p,width=5,height=3,units="in")

