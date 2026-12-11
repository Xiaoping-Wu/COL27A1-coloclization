# Post-regression eight-pattern clustering for h1=MT, h2=MNT, h3=PT.
# Usage: Rscript cluster_existing_effects.R effects.csv output_dir [covariance.csv]
# Required: SNP,beta_h1,beta_h2,beta_h3,se_h1,se_h2,se_h3
# Optional covariance file: SNP,cov_h1_h2,cov_h1_h3,cov_h2_h3
# This is an independently implemented Juliusdottir-style mixture classifier

library(optparse)
library(dplyr)
library(data.table)

parsed_opts <- list(
  make_option("--haplotype_effect",
              action = "store",
              default = NA,
              type = 'character'),
  make_option("--outdir",
              action = "store",
              default = NA,
              type = 'character')
)

if (interactive()) {
  opt <- list(haplotype_effect = "results/phased_haplotype_analysis/haplotype_regression_rs72760655.tsv",
              outdir = "results/phased_haplotype_analysis/"
  )
} else {
  opt <- parse_args(OptionParser(option_list = parsed_opts))
  
}

outdir <- opt$outdir
covfile <- NULL

d <- fread(opt$haplotype_effect,check.names=FALSE,stringsAsFactors=FALSE)
required <- c('SNP','beta_h1','beta_h2','beta_h3','se_h1','se_h2','se_h3')

# Patterns in original order PT,MT,MNT, then reordered to h1=MT,h2=MNT,h3=PT.
original <- rbind(c(1,1,0),c(1,0,0),c(0,1,0),c(0,1,1),
                  c(1,.5,-.5),c(-.5,.5,1),c(.5,1,.5),c(1,0,1))

mode_of_transmission <- c(
  "Fetal",
  "Fetal",
  "Fetal",
  "Maternal",
  "Fetal and maternal opposite direction",
  "Fetal and maternal opposite direction",
  "Fetal and maternal same direction",
  "Fetal and maternal same direction"
)

cluster_description <- c(
  "Independent of parent-of-origin",
  "Paternal transmitted only",
  "Maternal transmitted only",
  "Maternal",
  "Stronger fetal than maternal",
  "Stronger maternal than fetal",
  "Same effect",
  "No maternal transmitted effect"
)

patterns <- original[,c(2,3,1),drop=FALSE]
colnames(patterns) <- c('h1_MT','h2_MNT','h3_PT')
rownames(patterns) <- paste0('class',1:8)

print(data.frame(class=rownames(patterns),patterns,check.names=FALSE))


profile_class <- function(beta,Sigma){
  W <- solve(Sigma)
  ll <- numeric(8)
  scale <- numeric(8)
  
  for(k in 1:8){
    mu <- patterns[k,]
    denom <- as.numeric(crossprod(mu,W%*%mu))
    scale[k] <- as.numeric(crossprod(mu,W%*%beta))/denom
    r <- beta-scale[k]*mu
    ll[k] <- -0.5*as.numeric(crossprod(r,W%*%r))
  }
  list(ll=ll,scale=scale)
}

softmax <- function(z){
  if(anyNA(z) || any(z==Inf) || all(z == -Inf)) return(rep(NA_real_,length(z)))
  v <- exp(z-max(z))
  v/sum(v)
}

# Iteratively estimate global class mixture weights, using profiled likelihoods.
# This is an EM-like mixture fit, not the exact original script's optimization.
posterior_from <- function(ll,pi) {
  z <- sweep(ll,2,log(pmax(pi,1e-300)),'+')
  p <- t(vapply(seq_len(nrow(z)),function(i) softmax(z[i,]),numeric(ncol(z))))
  if(any(!is.finite(p))) stop('Non-finite posterior; inspect likelihoods')
  p
}

fit_mixture <- function(ll,maxit=1000L,tol=1e-9) {
  pi <- rep(1/ncol(ll),ncol(ll))
  for(iter in seq_len(maxit)) {
    p <- posterior_from(ll,pi)
    newpi <- colMeans(p)
    if(any(!is.finite(newpi))) stop('Invalid mixture weights')
    delta <- max(abs(newpi-pi))
    pi <- newpi
    if(delta < tol) break
  }
  list(pi=pi,posterior=posterior_from(ll,pi),iterations=iter,converged=delta<tol)
}


run_analysis <- function(use_cov=FALSE) {
  n <- nrow(d)
  ll <- matrix(NA_real_,n,8)
  scales <- matrix(NA_real_,n,8)
  reasons <- rep('',n)
  delta <- se_delta <- p_delta <- rep(NA_real_,n)
  beta_mat <- as.matrix(d[,.(beta_h1,beta_h2,beta_h3)])
  se_mat <- as.matrix(d[,.(se_h1,se_h2,se_h3)])
  for(i in seq_len(n)) {
    b <- beta_mat[i,]; se <- se_mat[i,]
    if(any(!is.finite(b))) {reasons[i] <- 'invalid_beta';next}
    if(any(!is.finite(se)) || any(se<=0)) {reasons[i] <- 'invalid_se';next}
    S <- diag(se^2,3)
    if(use_cov) {
      cc <- as.numeric(unlist(d[i,.(cov_h1_h2,cov_h1_h3,cov_h2_h3)],use.names=FALSE))
      if(any(!is.finite(cc))) {reasons[i] <- 'missing_covariance';next}
      S[1,2] <- S[2,1] <- cc[1]
      S[1,3] <- S[3,1] <- cc[2]
      S[2,3] <- S[3,2] <- cc[3]
    }
    if(any(!is.finite(S)) || is.null(tryCatch(chol(S),error=function(e) NULL))) {
      reasons[i] <- 'non_positive_definite_covariance';next
    }
    
    
    #z <- tryCatch(profile_class(b,S),error=function(e) NULL)
    z <- tryCatch(
      profile_class(b, S),
      error = function(e) {
        message("SNP: ", d$SNP[i],
                " | Error: ", conditionMessage(e))
        NULL
      }
    )
    
    
    
    if(is.null(z) || any(!is.finite(z$ll)) || any(!is.finite(z$scale))) {
      reasons[i] <- 'invalid_likelihood';next
    }
    ll[i,] <- z$ll;
    scales[i,] <- z$scale
    contrast <- c(1,-1,-1)
    delta[i] <- sum(contrast*b)
    se_delta[i] <- sqrt(as.numeric(crossprod(contrast,S%*%contrast)))
    p_delta[i] <- 2*pnorm(abs(delta[i]/se_delta[i]),lower.tail=FALSE)
  }
  
  keep <- reasons==''
  qc <- data.frame(SNP=d$SNP,retained=keep,reason=ifelse(keep,'ok',reasons))
  print(table(qc$reason))
  prefix <- if(use_cov) 'covariance' else 'diagonal'
  write.csv(qc,file.path(outdir,paste0(prefix,'_qc.csv')),row.names=FALSE)
  
  if(!any(keep)) stop('No valid SNPs for ',prefix)
  L <- ll[keep,,drop=FALSE]
  equal <- posterior_from(L,rep(1/8,8))
  mix <- fit_mixture(L)
  
  build <- function(post, method) {
    
    cls <- max.col(post, ties.method = "first")
    
    ans <- data.frame(
      SNP = d$SNP[keep],
      
      assigned_class = cls,
      
      mode_of_transmission =
        mode_of_transmission[cls],
      
      cluster_description =
        cluster_description[cls],
      
      max_probability = apply(post, 1, max),
      
      fitted_scale =
        scales[cbind(which(keep), cls)],
      
      delta = delta[keep],
      se_delta = se_delta[keep],
      p_delta = p_delta[keep],
      
      post,
      check.names = FALSE
    )
    
    # Rename posterior probability columns
    names(ans)[(ncol(ans)-7):ncol(ans)] <-
      paste0("Pr_class", 1:8)
    
    # Multiple-testing correction
    ans$fdr_delta <- p.adjust(
      ans$p_delta,
      method = "BH"
    )
    ans <- ans %>% distinct()
    
    ans <- inner_join(ans,d,by="SNP")
    # Save classification results
    write.csv(
      ans,
      file.path(
        outdir,
        paste0(prefix, "_", method, "_assignments_rs72760655.csv")
      ),
      row.names = FALSE
    )
    
    return(ans)
  }
  
  
  a <- build(equal,'equal_prior')
  b <- build(mix$posterior,'mixture_prior')
 
   comp <- data.frame(
    SNP = a$SNP,
    
    class_equal = a$assigned_class,
   
    class_mixture = b$assigned_class,
    
    prob_equal = a$max_probability,
    prob_mixture = b$max_probability,
    
    changed = a$assigned_class != b$assigned_class,
    
    posterior_TV =
      rowSums(abs(equal - mix$posterior)) / 2
  )
  
  fwrite(comp,file.path(outdir,paste0(prefix,'_prior_comparison_rs72760655.tsv')))
  fwrite(data.frame(class=1:8,mixture_weight=mix$pi),file.path(outdir,paste0(prefix,'_class_weights_rs72760655.tsv')))
  list(equal=a,mix=b,comp=comp,fit=mix,skipped=sum(!keep))
}

diagfit <- run_analysis(use_cov=FALSE)


if(!is.null(covfile)) {
  covfit <- run_analysis(TRUE)
  comparison <- merge(diagfit$mix[,c('SNP','assigned_class','max_probability'),drop=FALSE],
                      covfit$mix[,c('SNP','assigned_class','max_probability'),drop=FALSE],
                      by='SNP',suffixes=c('_diagonal','_covariance'))
  comparison$agreement <- comparison$assigned_class_diagonal==comparison$assigned_class_covariance
  write.csv(comparison,file.path(outdir,'diagonal_vs_covariance.csv'),row.names=FALSE)
}
pdf(file.path(outdir,'cluster_diagnostics_rs72760655.pdf'),width=11,height=8)
par(mfrow=c(2,2),mar=c(5,4,3,1))
barplot(tabulate(diagfit$mix$assigned_class,nbins=8),names.arg=1:8,
        xlab='Class',ylab='Number of SNPs',main='Mixture-prior assignments')
barplot(tabulate(diagfit$equal$assigned_class,nbins=8),names.arg=1:8,
        xlab='Class',ylab='Number of SNPs',main='Equal-prior assignments')
hist(diagfit$mix$max_probability,breaks=seq(0,1,by=.05),
     xlab='Maximum probability',main='Mixture assignment confidence')
barplot(diagfit$fit$pi,names.arg=1:8,xlab='Class',ylab='Mixture weight',main='Estimated class weights')
par(mfrow=c(1,1))
P <- as.matrix(diagfit$mix[,paste0('Pr_class',1:8),drop=FALSE])
P <- P[order(diagfit$mix$assigned_class),,drop=FALSE]
image(x=1:8,y=seq_len(nrow(P)),z=t(P),col=gray.colors(100,start=1,end=0),
      xlab='Class',ylab='SNP (ordered by class)',main='Mixture posterior probabilities',axes=FALSE)
axis(1,at=1:8);box()
dev.off()
cat('Input SNPs:',nrow(d),'\n')
cat('Retained diagonal SNPs:',nrow(diagfit$mix),'\n')
cat('Equal vs mixture assignment changes:',sum(diagfit$comp$changed),'\n')
cat('Mixture iterations:',diagfit$fit$iterations,'; converged:',diagfit$fit$converged,'\n')
cat('Output directory:',normalizePath(outdir),'\n')

