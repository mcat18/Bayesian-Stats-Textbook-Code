library(rethinking)

#Chapter 3
#https://rpubs.com/mschulist/statisticalrethinkingch3

#sampling from a grid approximatino
p_grid <- seq(from = 0, to=1, length.out = 1000)
prob_p <- rep(1, 1000)
prob_data <- dbinom(6, size = 9, prob = p_grid)
posterior <- prob_data * prob_p
posterior <- posterior/sum(posterior)

samples <- sample(p_grid, prob = posterior, size = 1e4, replace = TRUE)

plot(samples)

dens(samples)


#Intervals of defined boundaries 
#the posterior probability that the proportion of water is less than 0.5
sum(posterior[p_grid < 0.5])

#now doing the same calculation using the samples
sum(samples < 0.5)/1e4

#how much posterior probability lies between 0.5 and 0.75
sum(samples > 0.5 & samples < 0.75)/1e4

#Internals of defined mass

#suppose you want to know the boundaries of the lower 80% posterior probability 
quantile(samples, 0.8)

quantile(samples, c(0.1, 0.9))

p_grid <- seq(from = 0, to = 1, length.out = 1000)
prior <- rep(1,1000)
likelihood <- dbinom(3, size = 3, prob = p_grid)
posterior <- likelihood * prior
posterior <- posterior/sum(posterior)
samples <- sample(p_grid, sise = 1e4, replace = TRUE, prob = posterior)

PI(samples, prob = 0.5)

HPDI(samples, prob = 0.5)

#point estimates
p_grid[which.max(posterior)]

chainmode(samples, adj = 0.01)

mean(samples)
median(samples)

#calculate expected loss
sum(posterior * abs(0.5 - p_grid))

loss <- apply(p_grid, function(d) sum(posterior * abs(d-p_grid)))

p_grid[which.min(loss)]


#sampling to simulate prediction

dbinom(0:2, size = 2, prob = 0.7)

dummy_w <- rbinom(1e5, size = 9, prob = 0.7)
simplehist(dummy_w, xlab = "dummy water count")

#simulate predicted observations for a single value of p, say = 0.6, you can use rbinom to generate 
#random binomial samples
w <- rbinom(1e4, size = 9, prob = 0.6)
simplehist(w)

#to propagate parameter uncertainty into these predictions is replace value 0.6 with samples from the posterior
w <- rbinom(1e4, size = 9, prob = samples)

w <- rbinom(1e4, size = 9, prob = samples) # using prob = samples makes it weighted
simplehist(w, main = "Posterior Predictive Distribution of our Sampled Posterior")