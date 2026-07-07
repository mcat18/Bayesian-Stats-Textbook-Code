library(rethinking)

#compute the plausibility of getting a blue marble pg. 27
ways <- c(0, 3, 8, 9, 0)

ways/sum(ways)


#the likelihood of the data - 6 W's in nine tosses - under any value of p with: 
dbinom(6, size = 9, prob = 0.5)
#this number is the relative number of ways to get six water, holding p at 0.5 and N = W + L at nine
#p is the proportion of water on the globe 

#Grid Approximation p. 40-41

#in the context of the globe tossing problem, grid approximation works well. 
#1. Define the grid. This means you decide how many points to use in estimating the posterior, and then you make a list 
#of the parameter values on the grid
#2. Compute the value of the prior at each parameter value on the grid
#3. Compute the likelihood at each parameter value
#4. Compute the unstandardized posterior at each parameter value, by multiplying the prior by the likelihood 
#5. Standardize the posterior, by dividing each value by the sum of all values 

#define grid
p_grid <- seq(from = 0, to = 1, length.out = 20)

#define the prior

prior <- rep(1, 20)

#compute the likelihood at each value in grid
likelihood <- dbinom(6, size = 9, prob = p_grid)

#compute product of likelihood and prior
unstd.posterior <- likelihood * prior 

#standardize the posterior so it sums to 1
posterior <- unstd.posterior/sum(unstd.posterior)

#the above code makes a grid of only 20 pts. 

#display the posterior distribution 
plot(p_grid, posterior, type = "b", 
     xlab = "probability of water", ylab = "posterior probability")
mtext("20 points")

#Quadratic approximation 
#Find the posterior mode. This is usually accomplished by some optimization algorithm, a procedure that virtually
#climbs the posterior distribution. as of it were a mountain. 
#Once you find the peak of the posterior, you must estimate the curvature near the peak. This curvature is sufficient 
#to compute a quadratic approximation of the entire posterior distribution 

globe.qa <- quap(
  
  alist(
    W ~ dbinom(W+L, p),
    p ~ dunif(0,1)
        ), 
    data = list(W=6, L=3)
)

#display summary of quadratic approximation
precis(globe.qa)

#analytical calculation 

W <- 6
L <- 3

curve( dbeta(x, W+L, L+1), from = 0, to =1)

#quadratic approximation
curve(dnorm(x, 0.67, 0.16), lty = 2, add = TRUE)

#MCMC

n_samples <- 1000
p <- rep(NA, n_samples)
p[1] <- 0.5
W <- 6
L <- 3

for (i in 2:n_samples) {
  p_new <- rnorm(1, p[i-1], 0.1)
  if(p_new < 0) p_new <- abs(p_new)
  if(p_new > 1) p_new <- 2 - p_new
  q0 <- dbinom(W, W+L, p[i-1])
  q1 <- dbinom(W, W+L, p_new)
  p[i] <- ifelse(runif(1) < q1/q0, p_new, p[i-1])
}

dens(p, xlim = c(0,1))
curve(dbeta(x, W+1, L+1, lty = 2, add = TRUE))