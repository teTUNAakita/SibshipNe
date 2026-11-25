# Appendix S4.2: Individual-based reproductive model
# Copyright: generated for research use; base R + optional Rcpp acceleration.
#
# MODEL: equal numbers of breeding females and males; independent Gamma(a,1)
# reproductive propensities, normalized within sex. Offspring are assigned
# independently to mothers and fathers conditional on those propensities.
#
# FAST BACKEND: integrate out the latent Gamma weights. The resulting finite
# Dirichlet-multinomial parental allocations are EXACT, not approximated.
# IMPORTANT: since weights are integrated out, the population-level reference
# N_eff below is the MARGINAL effective size, not the realized effective size
# of the particular latent parental population in each replicate.
#
# Run pilot: source('sim_individual_S4_2.R')
# Full run:  Sys.setenv(IBM_MODE='full'); source('sim_individual_S4_2.R')
# Or set IBM_MODE=full in your shell before Rscript.
# Optional explicit-Gamma validation: set IBM_VALIDATE_EXPLICIT=yes (pilot first).
MODE <- tolower(Sys.getenv('IBM_MODE', 'pilot'))
stopifnot(MODE %in% c('pilot','full'))
R_REPS <- if (MODE == 'full') 10000L else 200L
BASE_SEED <- 20261112L
N_GRID <- c(100L, 200L, 400L, 800L)
NEFF_GRID <- c(4000, 16000, 64000, 256000)
RHO_GRID <- c(1, 0.2, 0.05, 0.02, 0.01, 0.005)
ALPHA_CI <- 0.05
OUT_DIR <- paste0('individual_S4_2_', MODE)
USE_RCPP <- TRUE        # Uses compiled code if Rcpp is installed; pure R otherwise
VALIDATE_EXPLICIT <- tolower(Sys.getenv('IBM_VALIDATE_EXPLICIT','no')) == 'yes'
VALIDATION_REPS <- if (MODE == 'full') 1000L else 200L
EXPLICIT_MAX_PARENT_PER_SEX <- 200000L

dir.create(OUT_DIR, recursive=TRUE, showWarnings=FALSE)
set.seed(BASE_SEED)

# ---------- Model parameterization ----------
# If p_i = w_i/sum_j w_j, w_i iid Gamma(a,1), the p_i have a symmetric
# Dirichlet(a,...,a) distribution. For Np parents of one sex,
# E(sum_i p_i^2) = (a+1)/(Np*a+1) = qbar.
# For equal sexes, N_eff,marginal = 4/(2*qbar) = 2/qbar.
# rho = N_eff/N_total approximately equals a/(a+1).
# Np chosen to match target marginal N_eff, accounting for finite Np.
make_parameters <- function(target_neff, rho) {
  if (rho == 1) {
    a <- Inf
    Np <- as.integer(round(target_neff/2))
    qbar <- 1/Np
    q_var <- 0
  } else {
    a <- rho/(1-rho)
    Np <- as.integer(round((target_neff*(a+1)/2 - 1)/a))
    if (Np < 2 || is.na(Np)) stop('Invalid parental pool size')
    A <- Np*a
    qbar <- (a+1)/(A+1)
    # Exact second moment of the Dirichlet Simpson concentration Q=sum p_i^2.
    den <- prod(A + 0:3)
    EQ2 <- Np*prod(a + 0:3)/den + Np*(Np-1)*(a*(a+1))^2/den
    q_var <- max(0, EQ2 - qbar^2)
  }
  list(Np=Np, a=a, N_total=2*as.double(Np),
       Neff_marginal=2/qbar, qbar=qbar,
       cv_Q_realized=sqrt(q_var)/qbar,
       rho_realized_marginal=(2/qbar)/(2*Np))
}

# ---------- Fast exact parental allocation ----------
# Finite Dirichlet-multinomial Polya predictive identity:
# Pr(parent at t+1 is a random previously sampled parent) = t/(Np*a+t).
# Otherwise draw a uniform label among all Np parents.
# This gives the EXACT joint offspring-parent allocation after integrating
# out the Gamma weights. No Np-length array is ever allocated.

sim_counts_base_one <- function(n, Np, a) {
  sample_sex <- function() {
    parent <- integer(n)
    parent[1L] <- sample.int(Np,1L)
    if (is.infinite(a)) {
      if (n > 1L) parent[-1L] <- sample.int(Np,n-1L,replace=TRUE)
    } else if (n > 1L) {
      A <- Np*a
      for (t in 2L:n) {
        if (runif(1L) < (t-1)/(A+t-1)) {
          parent[t] <- parent[sample.int(t-1L,1L)]
        } else {
          parent[t] <- sample.int(Np,1L)
        }
      }
    }
    parent
  }
  mother <- sample_sex()
  father <- sample_sex()
  shared_pairs <- function(ids) {
    x <- as.integer(tabulate(match(ids,unique(ids))))
    sum(x*(x-1)/2)
  }
  mat <- shared_pairs(mother)
  pat <- shared_pairs(father)
  pair <- paste(mother, father, sep=':')
  fs <- shared_pairs(pair)
  hs <- mat + pat - 2*fs
  c(H=as.integer(hs), F=as.integer(fs))
}

sim_counts_base <- function(n, Np, a, R) {
  ans <- matrix(0L, nrow=R, ncol=2L, dimnames=list(NULL,c('H','F')))
  for (r in seq_len(R)) ans[r,] <- sim_counts_base_one(n,Np,a)
  ans
}

sim_counts_cpp <- NULL
if (USE_RCPP && requireNamespace('Rcpp',quietly=TRUE)) {
  # Compiled version performs all R replicates for one scenario within C++.
  # It uses the same exact predictive process as sim_counts_base_one().
  tryCatch({
    Rcpp::cppFunction(
      code = '
      Rcpp::IntegerMatrix ibm_dirichlet_counts_cpp(int n, int Np,
                                                     double a, int reps) {
        Rcpp::IntegerMatrix out(reps, 2);
        std::vector<int> mother(n), father(n), sm(n), sf(n);
        std::vector< std::pair<int,int> > pairs(n);
        bool uniform = !R_finite(a);
        double A = uniform ? 0.0 : Np*a;
        for (int rep=0; rep<reps; ++rep) {
          for (int sex=0; sex<2; ++sex) {
            std::vector<int>& ids = (sex==0 ? mother : father);
            for (int t=0; t<n; ++t) {
              double p_old = uniform ? 0.0 : ((double)t)/(A+t);
              if (t>0 && R::runif(0.0,1.0) < p_old) {
                int prev = (int)(R::runif(0.0,1.0)*t);
                ids[t] = ids[prev];
              } else {
                ids[t] = (int)(R::runif(0.0,1.0)*Np)+1;
              }
            }
          }
          sm = mother; sf = father;
          std::sort(sm.begin(),sm.end());
          std::sort(sf.begin(),sf.end());
          int mat=0, pat=0, fs=0;
          for (int t=0; t<n;) {
            int u=t+1; while(u<n && sm[u]==sm[t]) ++u;
            mat += (u-t)*(u-t-1)/2; t=u;
          }
          for (int t=0; t<n;) {
            int u=t+1; while(u<n && sf[u]==sf[t]) ++u;
            pat += (u-t)*(u-t-1)/2; t=u;
          }
          for (int t=0;t<n;++t) pairs[t]=std::make_pair(mother[t],father[t]);
          std::sort(pairs.begin(),pairs.end());
          for (int t=0; t<n;) {
            int u=t+1; while(u<n && pairs[u]==pairs[t]) ++u;
            fs += (u-t)*(u-t-1)/2; t=u;
          }
          out(rep,0)=mat+pat-2*fs;
          out(rep,1)=fs;
        }
        Rcpp::colnames(out)=Rcpp::CharacterVector::create("H","F");
        return out;
      }',
      includes='#include <algorithm>\n#include <utility>\n#include <vector>',
      plugins='cpp11', env=environment())
    sim_counts_cpp <- get('ibm_dirichlet_counts_cpp',envir=environment())
  }, error=function(e) {
    warning('Rcpp compilation failed; falling back to base R: ',conditionMessage(e))
  })
}

sample_ibm_counts <- function(n, Np, a, R) {
  if (!is.null(sim_counts_cpp)) return(sim_counts_cpp(n,Np,a,R))
  sim_counts_base(n,Np,a,R)
}

# ---------- Common estimators (identical to Appendix S4.1) ----------
rb_estimate <- function(H, F, M) {
  state <- unique(data.frame(H=as.integer(H), F=as.integer(F)))
  fac <- vapply(seq_len(nrow(state)),function(i) {
    h <- state$H[i]; f <- state$F[i]
    z <- 0:h
    sum(dbinom(z,size=h,prob=0.5)/(f+z+1))
  },numeric(1))
  keys <- paste(state$H,state$F,sep=':')
  idx <- match(paste(H,F,sep=':'),keys)
  2*(M+1)*fac[idx]
}

scaled_poisson_ci <- function(H,F,M,alpha=0.05) {
  K <- H+2*F
  lo <- numeric(length(K)); up <- rep(Inf,length(K))
  pos <- K>0
  if (any(pos)) {
    delta <- (H[pos]+4*F[pos])/K[pos]
    xeff <- K[pos]/delta
    lo[pos] <- 8*M/(delta*qchisq(1-alpha/2,df=2*(xeff+1)))
    up[pos] <- 8*M/(delta*qchisq(alpha/2,df=2*xeff))
  }
  if (any(!pos)) lo[!pos] <- 2*M/(-log(alpha/2))
  list(lower=lo,upper=up)
}

# ---------- Summaries for the marginal parameter ----------
summarize_ibm <- function(counts, n, target_neff, rho, p, reps) {
  H <- counts[,1]; F <- counts[,2]; K <- H+2*F
  M <- choose(n,2)
  truth <- p$Neff_marginal
  rb <- rb_estimate(H,F,M)
  mo <- rep(Inf,length(K)); mo[K>0] <- 4*M/K[K>0]
  ci <- scaled_poisson_ci(H,F,M,ALPHA_CI)
  covered <- ci$lower<=truth & truth<=ci$upper
  re_rb <- rb/truth-1
  re_mo <- mo[K>0]/truth-1
  average_selected <- function(x, index) if (any(index)) mean(x[index]) else NA_real_
  stats <- data.frame(
    n=n, M=M, N_eff_target=target_neff,
    N_eff_marginal=truth, N_breeders_total=p$N_total,
    N_parents_each_sex=p$Np, rho_input=rho,
    rho_marginal=p$rho_realized_marginal,
    gamma_shape_a=if (is.infinite(p$a)) NA_real_ else p$a,
    CV_parental_Q=p$cv_Q_realized,
    expected_K_nominal=4*M/truth,
    expected_H_nominal=M*(2*p$qbar-2*p$qbar^2),
    expected_F_nominal=M*p$qbar^2,
    mean_H=mean(H),mean_F=mean(F),mean_K=mean(K),
    RB_relative_bias=mean(re_rb),
    RB_relative_RMSE=sqrt(mean(re_rb^2)),
    RB_median_relative_error=median(re_rb),
    moment_prob_infinite=mean(K==0),
    moment_conditional_relative_bias=if (any(K>0)) mean(re_mo) else NA_real_,
    moment_conditional_relative_RMSE=if (any(K>0)) sqrt(mean(re_mo^2)) else NA_real_,
    coverage=mean(covered),
    coverage_MC_SE=sqrt(mean(covered)*(1-mean(covered))/reps),
    coverage_F_zero=average_selected(covered,F==0),
    n_F_zero=sum(F==0),
    coverage_F_zero_H_positive=average_selected(covered,F==0 & H>0),
    n_F_zero_H_positive=sum(F==0 & H>0),
    prob_zero_kin=mean(K==0),
    prob_infinite_upper_CI=mean(is.infinite(ci$upper)),
    observed_pair_VMR=if (mean(K)>0) var(K)/mean(K) else NA_real_,
    # Poisson-approximation benchmark, NOT expected to hold with overlapping pairs:
    predicted_delta=if (p$qbar>0) (2*p$qbar-2*p$qbar^2+4*p$qbar^2)/
      (2*p$qbar-2*p$qbar^2+2*p$qbar^2) else NA_real_,
    replicates=reps, truth_reference='marginal',
    stringsAsFactors=FALSE)
  stats
}

# ---------- Run 96 scenarios; save each scenario immediately ----------
grid <- expand.grid(n=N_GRID, N_eff_target=NEFF_GRID, rho=RHO_GRID,
                    KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
# Reorder for simple inspection of N_eff and rho effects
ord <- order(grid$rho, grid$N_eff_target, grid$n, decreasing=FALSE)
grid <- grid[ord, , drop=FALSE]
row.names(grid) <- NULL

all_results <- vector('list',nrow(grid))
for (i in seq_len(nrow(grid))) {
  g <- grid[i,]
  p <- make_parameters(g$N_eff_target,g$rho)
  fp <- file.path(OUT_DIR,sprintf('scenario_%03d.csv',i))
  if (file.exists(fp)) {
    old <- read.csv(fp, stringsAsFactors=FALSE)
    if (nrow(old)==1L && old$replicates[1L]==R_REPS &&
        old$n[1L]==g$n && old$N_eff_target[1L]==g$N_eff_target &&
        old$rho_input[1L]==g$rho) {
      all_results[[i]] <- old
      message(sprintf('%03d/%03d already completed; loaded checkpoint',i,nrow(grid)))
      next
    }
  }
  set.seed(BASE_SEED + i)
  counts <- sample_ibm_counts(g$n,p$Np,p$a,R_REPS)
  all_results[[i]] <- summarize_ibm(counts,g$n,g$N_eff_target,g$rho,p,R_REPS)
  # Checkpoint each scenario so an interrupted run can resume.
  write.csv(all_results[[i]],fp,row.names=FALSE)
  message(sprintf('%03d/%03d | n=%d | N_eff(target)=%g | rho=%g | E[K]=%.3f | coverage=%.3f',
                  i,nrow(grid),g$n,g$N_eff_target,g$rho,
                  all_results[[i]]$expected_K_nominal,all_results[[i]]$coverage))
}

summary_table <- do.call(rbind,all_results)
write.csv(summary_table,file.path(OUT_DIR,'Table_S2_individual_full.csv'),row.names=FALSE)
key <- c('n','N_eff_target','rho_input','expected_K_nominal',
         'RB_relative_bias','RB_relative_RMSE',
         'moment_prob_infinite','coverage','coverage_MC_SE',
         'CV_parental_Q','observed_pair_VMR','predicted_delta')
write.csv(summary_table[,key],file.path(OUT_DIR,'individual_key_metrics.csv'),row.names=FALSE)

# ---------- Exploratory figures ----------
plot_grid <- function(metric, filename, ylab, ref=NULL) {
  png(file.path(OUT_DIR,filename),width=1400,height=950,res=160)
  on.exit(dev.off())
  oldpar <- par(mfrow=c(2,2), mar=c(4,4,3,1),oma=c(0,0,1,0))
  on.exit(par(oldpar),add=TRUE)
  cols <- seq_along(RHO_GRID)
  ylim <- range(summary_table[[metric]],ref,finite=TRUE)
  for (j in seq_along(NEFF_GRID)) {
    d <- subset(summary_table,N_eff_target==NEFF_GRID[j])
    plot(NA,xlim=range(d$expected_K_nominal),ylim=ylim,
         xlab='Expected weighted kin count, E[K]',ylab=ylab,
         main=paste('Target N_eff =',NEFF_GRID[j]),las=1)
    if (!is.null(ref)) abline(h=ref,lty=2)
    for (k in seq_along(RHO_GRID)) {
      s <- subset(d,rho_input==RHO_GRID[k]); s <- s[order(s$expected_K_nominal),]
      lines(s$expected_K_nominal,s[[metric]],type='b',pch=14+k,col=cols[k])
    }
    if (j==1L) legend('topright',legend=paste('rho =',RHO_GRID),
                      col=cols,pch=14+seq_along(RHO_GRID),lty=1,cex=0.6,bty='n')
  }
}
plot_grid('RB_relative_bias','IBM_RB_bias.png','Relative bias (RB)',ref=0)
plot_grid('RB_relative_RMSE','IBM_RB_RMSE.png','Relative RMSE (RB)')
plot_grid('coverage','IBM_CI_coverage.png','95% CI coverage',ref=0.95)
plot_grid('observed_pair_VMR','IBM_K_variance_mean_ratio.png','Var(K) / E(K)')

# ---------- Optional EXACT latent-weight reference check ----------
# This is a separate diagnostic: explicit Gamma weights provide the *realized*
# N_eff = 4/(sum_i p_mother,i^2 + sum_j p_father,j^2).
# It is computationally expensive and therefore limited to modest Np and a
# selected scenario; it is not silently combined with the marginal results.
if (VALIDATE_EXPLICIT) {
  validate_n <- 200L
  validate_neff <- 4000
  validate_rho <- 0.2
  p <- make_parameters(validate_neff,validate_rho)
  if (p$Np > EXPLICIT_MAX_PARENT_PER_SEX) {
    stop('Explicit validation exceeds EXPLICIT_MAX_PARENT_PER_SEX')
  }
  set.seed(BASE_SEED+999L)
  M <- choose(validate_n,2)
  H <- F <- integer(VALIDATION_REPS)
  truth_realized <- numeric(VALIDATION_REPS)
  for (r in seq_len(VALIDATION_REPS)) {
    if (is.infinite(p$a)) {
      pm <- pf <- rep(1/p$Np,p$Np)
    } else {
      wm <- rgamma(p$Np,shape=p$a,rate=1)
      wf <- rgamma(p$Np,shape=p$a,rate=1)
      pm <- wm/sum(wm); pf <- wf/sum(wf)
    }
    truth_realized[r] <- 4/(sum(pm^2)+sum(pf^2))
    mo <- sample.int(p$Np,validate_n,replace=TRUE,prob=pm)
    fa <- sample.int(p$Np,validate_n,replace=TRUE,prob=pf)
    n_pairs <- function(v) { z<-tabulate(match(v,unique(v)));sum(z*(z-1)/2) }
    fs <- n_pairs(paste(mo,fa,sep=':'))
    H[r] <- n_pairs(mo)+n_pairs(fa)-2*fs; F[r] <- fs
    if (r %% 100L == 0L) message('Explicit validation ',r,'/',VALIDATION_REPS)
  }
  RB <- rb_estimate(H,F,M)
  ci <- scaled_poisson_ci(H,F,M,ALPHA_CI)
  chk <- data.frame(
    n=validate_n, rho=validate_rho, target=validate_neff,
    replicates=VALIDATION_REPS,
    mean_realized_Neff=mean(truth_realized),
    sd_realized_Neff=sd(truth_realized),
    marginal_reference=p$Neff_marginal,
    bias_vs_realized=mean(RB/truth_realized-1),
    bias_vs_marginal=mean(RB/p$Neff_marginal-1),
    RMSE_vs_realized=sqrt(mean((RB/truth_realized-1)^2)),
    RMSE_vs_marginal=sqrt(mean((RB/p$Neff_marginal-1)^2)),
    coverage_vs_realized=mean(ci$lower<=truth_realized & truth_realized<=ci$upper),
    coverage_vs_marginal=mean(ci$lower<=p$Neff_marginal & p$Neff_marginal<=ci$upper)
  )
  write.csv(chk,file.path(OUT_DIR,'explicit_realized_truth_validation.csv'),row.names=FALSE)
  print(chk)
}

message('Completed ',nrow(summary_table),' scenarios with ',R_REPS,' replicates each.')
message('Reference parameter: marginal effective size (NOT latent realized N_eff).')
message('Files saved in: ',normalizePath(OUT_DIR))
