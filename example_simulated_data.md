example_simulated_data.R
================
panos
2026-12-11

``` r
source('joint_mix.R')
library('label.switching')
library('flexmix')
library('mclust')
library('coda')

dir.create("output", showWarnings = FALSE)


set.seed(3)
n  <- 150
K  <- 3
p  <- rep(1/3, 3)
b  <- list(c(3, 2), c(-0.5, -1.5), c(-4, 2))   
lo <- c(-3, -1, 1); up <- c(-1, 1, 3)          
sd <- 0.5

z_true <- sample(1:K, n, replace = TRUE, prob = p)
x1     <- runif(n, lo[z_true], up[z_true])
y      <- sapply(1:n, function(i) b[[z_true[i]]][1] + b[[z_true[i]]][2]*x1[i]) +
          rnorm(n, sd = sd)          
# plot the data

plot(x1, y)          
```

![](example_simulated_data_files/figure-gfm/unnamed-chunk-1-1.png)<!-- -->

``` r
X <- as.matrix(x1)  # the input design-matrix. No constant term needed - it is included by default in our model.
#       INITIALIZATION using a random partition with 10 clusters. In general it suggested to initialize using flexmix.
initial_values <- vector("list", length = 1)
set.seed(1)
        initial_values$z <- sample(10, n, replace = TRUE)

#       The following is the main function for the telescoping sampler of the paper
#               here we will only run a single chain for 6000 MCMC iterations (for illustration purposes)       
    fit <- telescoping_sampler(x_data = X, y_data = y, mcmc_iter = 6000, thin = 10, K_max = 10,
                    r = 1,                  
                    s = 10^{-2},
                    sigma2_alpha = 10^3,
                    a = 0.01,
                    b = 0.01,
                    verbose = FALSE,
                    initial_values = initial_values,
                    nu_l = 6, nu_r = 3,     #dirichlet alpha prior parameters
                    a_lambda = 1, a_pi = 4, b_pi = 3, #bnb prior parameters
                    s2_a = 5, # scale for mh proposal
                    warm_up = 5,
                    initial_warm_up = 1  
            )

#       plot of the sampled values of the number of clusters
#   png("output/plot1.png", width = 1200, height = 800, res = 150)
    par(mfrow = c(1,1))
        matplot(cbind(fit$nComponents, fit$nClusters), lwd = 2, type = "l", col = 2:3, xlab = "iteration (x 10)", ylab = "")
        legend("topright", c("number of components", "number of clusters"), col = 2:3, lty = 1:2, lwd = 2)
```

![](example_simulated_data_files/figure-gfm/unnamed-chunk-1-2.png)<!-- -->

``` r
#   dev.off()
    
#       burn the first 1000 iterations (the chain is thinned every 10 iteration)
        burn <- 100
#       retained MCMC draws of the number of clusters
        nClusters <- fit$nClusters[-(1:burn)]
        print(table(nClusters))
```

    ## nClusters
    ##   3   4 
    ## 499   1

``` r
#       retained MCMC draws of allocation variables     
        z_sim <- fit$z[-(1:burn),]      
        # most probable number of clusters
        K_hat =  as.numeric(names(which.max(table(nClusters))))
#----------------------------------------------------------------------------------------------
#   The following undoes possible label-switching        
#----------------------------------------------------------------------------------------------
#       log-posterior density (up to normalizing const) 
        logP <- fit$logP[-(1:burn)]
#       undo label switching conditional on K_hat
        z_values <- z_sim[which(nClusters == K_hat),]
        l_values <- logP[which(nClusters == K_hat)]       
        map_index <- which.max(l_values)
        zpivot = z_values[map_index,]
        myZ <- t(apply(z_values, 1, function(x)as.numeric(as.character(factor(x, labels = 1:K_hat)))  ))
        ls <- label.switching(method = 'ECR', zpivot = zpivot, z = myZ, groundTruth = z_true)
```

    ## 
    ##     [WARNING]: K is not provided. According to input it is assumed that K = 3. 
    ##     ......................................................................................
    ##     . Method                         Time (sec)           Status                         . 
    ##     ......................................................................................
    ##     . ECR                            0.05                 OK                             . 
    ##     ......................................................................................
    ## 
    ##     Relabelling all methods according to ground truth ... done!
    ##     Retrieve the 1 permutation arrays by typing:
    ##         [...]$permutations$"ECR"
    ##     Retrieve the 1 best clusterings: [...]$clusters
    ##     Retrieve the 1 CPU times: [...]$timings
    ##     Retrieve the 2 X 2 similarity matrix: [...]$similarity
    ##     Label switching finished. Total time: 0.1 seconds.

``` r
#       estimated clustering after undoing label-switching      
        z_hat <- ls$clusters[1,]
#   reorder MCMC values of regression coefficients per cluster, conditional on K_hat
        K <- K_hat
        p <- dim(X)[2]
        beta_output <- array(data = NA, dim = c(dim(myZ)[1], K, p))
        alpha_output <- array(data = NA, dim = c(dim(myZ)[1], K,1))        
        ind <- which(nClusters == K_hat)
        for(k in 1:K){
                beta_output[,k,] <- fit$beta[burn+ind,,k]
                alpha_output[,k,1] <- fit$alpha[burn+ind,k]                
        }
        activeComponents <- as.numeric(names(table(myZ)))
        beta_permuted <-  permute.mcmc(beta_output, ls$permutations$ECR)
        alpha_permuted <-  permute.mcmc(alpha_output, ls$permutations$ECR)[[1]][,,1]
        beta_mcmc2 <- array(data = NA, dim = c(dim(myZ)[1], p, length(activeComponents)))
        for(j in 1:p){
                beta_mcmc2[,j,] <- beta_permuted$output[1:(dim(myZ)[1]),,j]
        }
#----------------------------------------------------------------------------------------------        
#       confusion matrix between estimated and true clusters  
        print("confusion matrix with respect to the true clustering")  
```

    ## [1] "confusion matrix with respect to the true clustering"

``` r
        print(table(z_true, z_hat) )
```

    ##       z_hat
    ## z_true  1  2  3
    ##      1 42  5  0
    ##      2  0 52  6
    ##      3  0  0 45

``` r
#       adjusted Rand Index
        print("Adjusted Rand Index")
```

    ## [1] "Adjusted Rand Index"

``` r
        print(adjustedRandIndex(z_true, z_hat))
```

    ## [1] 0.7882732

``` r
#   posterior mean estmates conditional on K = K_hat    
    alpha_hat <- apply(alpha_permuted, 2, mean)
    beta_hat <- apply(beta_mcmc2[,1,], 2, mean)
   
#   draw data and estimated regression lines with estimated clusters       
        
cols = c('#D55E00', '#0072B2', '#009E73', '#CC79A7')[1:K]     
#png("output/plot2.png", width = 1200, height = 800, res = 150)
plot(cbind(X[,1], y), pch = 19, cex = 0.7, col = adjustcolor(cols[z_hat], alpha.f = 0.6), xlab = "x", main = "BGCWM")
for(k in 1:K_hat){
    ind <- which(z_hat == k)
    xg <- seq(range(X[ind,1])[1]-0.1, range(X[ind,1])[2]+0.1, length.out = 100)
    Xg <- cbind(1, xg)
    bk <- cbind(alpha_permuted[,k], beta_mcmc2[,1,k])
    lines_draws <- bk %*% t(Xg)               # draws x grid
    lo <- apply(lines_draws, 2, quantile, probs = 0.025)
    up <- apply(lines_draws, 2, quantile, probs = 0.975)
    polygon(c(xg, rev(xg)), c(lo, rev(up)),
        col = adjustcolor(cols[k], alpha.f = 0.25), border = NA)
    lines(xg, Xg %*% colMeans(bk), col = cols[k], lwd = 3)
}
```

![](example_simulated_data_files/figure-gfm/unnamed-chunk-1-3.png)<!-- -->

``` r
#dev.off()

#   compute posterior summaries conditional on K = K_hat
#   regression constant term per cluster
a_summary <- summary(as.mcmc(alpha_permuted))
a_summary <- cbind(a_summary$statistics[,'Mean'], a_summary$statistics[,'SD'], a_summary$quantiles[,c(1,5)])
colnames(a_summary)[1:2] <- c('Mean', 'SD')
rownames(a_summary) <- paste0('cluster_', 1:K_hat)
print("Summary for constant term per cluster")
```

    ## [1] "Summary for constant term per cluster"

``` r
print(a_summary)
```

    ##                 Mean         SD       2.5%     97.5%
    ## cluster_1  2.2481599 0.33761403  1.6129057  2.934483
    ## cluster_2 -0.5344684 0.07055244 -0.6683685 -0.397322
    ## cluster_3 -3.8720817 0.33524089 -4.5488713 -3.224768

``` r
#   regression coefficient term per cluster
b_summary <- summary(as.mcmc(beta_mcmc2[,1,]))
b_summary <- cbind(b_summary$statistics[,'Mean'], b_summary$statistics[,'SD'], b_summary$quantiles[,c(1,5)])
colnames(b_summary)[1:2] <- c('Mean', 'SD')
rownames(b_summary) <- paste0('cluster_', 1:K_hat)
print("Summary for regression slope term per cluster")
```

    ## [1] "Summary for regression slope term per cluster"

``` r
print(b_summary)
```

    ##                Mean        SD      2.5%      97.5%
    ## cluster_1  1.615224 0.1527240  1.324075  1.9251484
    ## cluster_2 -1.155819 0.1252997 -1.393843 -0.9175093
    ## cluster_3  2.037218 0.1693329  1.701047  2.3595179

``` r
#rmarkdown::render("example_simulated_data.R", output_format = "github_document")
```
