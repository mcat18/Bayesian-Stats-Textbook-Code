library(rethinking)
library(dplyr)

sppnames <- c("afarnesis", "africanus", "habilis", "boisei", 
              "rudolfensis", "ergaster", "sapiens")

brainvolcc <- c(438, 452, 612, 521, 752, 871, 1350)

masskg <- c(37.0, 35.5, 34.5, 41.5, 55.5, 61.0, 53.5)

d <- data.frame(specis = sppnames, brain = brainvolcc, mass = masskg)

d$mass_std <- (d$mass - mean(d$mass))/sd(d$mass)

d$brain_std <- d$brain / max(d$brain)

m7.1 <- quap(
  alist(
    brain_std ~ dnorm(mu, exp(log_sigma)), 
    mu <- a + b*mass_std, 
    a ~ dnorm(0.5, 1), 
    b ~ dnorm(0, 10), 
    log_sigma ~ dnorm(0, 1)
  ), data = d
)


set.seed(12)
s <- sim(m7.1)
r <- apply(s, 2, mean) - d$brain_std
resid_var <- var2(r)
outcome_var <- var2(d$brain_std)
1 - resid_var/outcome_var

R2_is_bad <- function(quap_fit) {
  s <- sim(quap_fit, refresh = 0)
  r <- apply(s, 2, mean) - d$brain_std
  1 - var2(r)/var2(d$brain_std)
}


m7.2 <- quap(
  alist(
    brain_std ~ dnorm(mu, exp(log_sigma)), 
    mu <- a + b[1]*mass_std + b[2]*mass_std^2, 
    a ~ dnorm(0.5, 1), 
    b ~ dnorm(0, 10), 
    log_sigma ~ dnorm(0,1)
  ), data = d, start = list(b=rep(0,2))
)

m7.3 <- quap(
  alist(
    brain_std ~ dnorm(mu, exp(log_sigma)), 
    mu <- a + b[1]*mass_std + b[2]*mass_std^2 + b[3]*mass_std^3, 
    a ~ dnorm(0.5, 1), 
    b ~ dnorm(0, 10), 
    log_sigma ~ dnorm(0,1)
  ), data = d, start = list(b=rep(0,3))
)

m7.4 <- quap(
  alist(
    brain_std ~ dnorm(mu, exp(log_sigma)), 
    mu <- a + b[1]*mass_std + b[2]*mass_std^2 + b[3]*mass_std^3
    + b[4]*mass_std^4, 
    a ~ dnorm(0.5, 1), 
    b ~ dnorm(0, 10), 
    log_sigma ~ dnorm(0,1)
  ), data = d, start = list(b=rep(0,4))
)

m7.5 <- quap(
  alist(
    brain_std ~ dnorm(mu, exp(log_sigma)), 
    mu <- a + b[1]*mass_std + b[2]*mass_std^2 + b[3]*mass_std^3
    + b[4]*mass_std^4 + b[5]*mass_std^5, 
    a ~ dnorm(0.5, 1), 
    b ~ dnorm(0, 10), 
    log_sigma ~ dnorm(0,1)
  ), data = d, start = list(b=rep(0,5))
)

m7.6 <- quap(
  alist(
    brain_std ~ dnorm(mu, exp(log_sigma)), 
    mu <- a + b[1]*mass_std + b[2]*mass_std^2 + b[3]*mass_std^3
    + b[4]*mass_std^4 + b[5]*mass_std^5 + b[6]*mass_std^6, 
    a ~ dnorm(0.5, 1), 
    b ~ dnorm(0, 10), 
    log_sigma ~ dnorm(0,1)
  ), data = d, start = list(b=rep(0,6))
)

post <- extract.samples(m7.1)
mass_seq <- seq(from=min(d$mass_std), to = max(d$mass_std), length.out=100)
l <- link(m7.1,, data = list(mass_std=mass_seq))
mu <- apply(l, 2, mean)
ci <- apply(l, 2, PI)
plot(brain_std ~ mass_std, data = d)
lines(mass_seq, mu)
shade(ci, mass_seq)

post <- extract.samples(m7.2)
mass_seq <- seq(from=min(d$mass_std), to = max(d$mass_std), length.out=100)
l <- link(m7.2,, data = list(mass_std=mass_seq))
mu <- apply(l, 2, mean)
ci <- apply(l, 2, PI)
plot(brain_std ~ mass_std, data = d)
lines(mass_seq, mu)
shade(ci, mass_seq)

post <- extract.samples(m7.3)
mass_seq <- seq(from=min(d$mass_std), to = max(d$mass_std), length.out=100)
l <- link(m7.3, data = list(mass_std=mass_seq))
mu <- apply(l, 2, mean)
ci <- apply(l, 2, PI)
plot(brain_std ~ mass_std, data = d)
lines(mass_seq, mu)
shade(ci, mass_seq)

post <- extract.samples(m7.4)
mass_seq <- seq(from=min(d$mass_std), to = max(d$mass_std), length.out=100)
l <- link(m7.4, data = list(mass_std=mass_seq))
mu <- apply(l, 2, mean)
ci <- apply(l, 2, PI)
plot(brain_std ~ mass_std, data = d)
lines(mass_seq, mu)
shade(ci, mass_seq)

post <- extract.samples(m7.5)
mass_seq <- seq(from=min(d$mass_std), to = max(d$mass_std), length.out=100)
l <- link(m7.5, data = list(mass_std=mass_seq))
mu <- apply(l, 2, mean)
ci <- apply(l, 2, PI)
plot(brain_std ~ mass_std, data = d)
lines(mass_seq, mu)
shade(ci, mass_seq)

post <- extract.samples(m7.6)
mass_seq <- seq(from=min(d$mass_std), to = max(d$mass_std), length.out=100)
l <- link(m7.6, data = list(mass_std=mass_seq))
mu <- apply(l, 2, mean)
ci <- apply(l, 2, PI)
plot(brain_std ~ mass_std, data = d)
lines(mass_seq, mu)
shade(ci, mass_seq)

#the above show how adding more and more to the model makes it perform better. However, 
#we should not be adding a lot of variables to a model

#Post-treatment bias
set.seed(71)

#number of plants
N <- 100

#simulate initial height
h0 <- rnorm(N, 10, 2)

#assign treatments and simulate fungus and growth
treatment <- rep(0:1, each=N/2)
fungus <- rbinom(N, size = 1, prob = 0.5 - treatment*0.4)
h1 <- h0 * rnorm(N, 5 - 3*fungus)

#compose a clean data frame
d <- data.frame(h0=h0, h1=h1, treatment=treatment, fungus=fungus)
precis(d)

sim_p <- rlnorm(1e4, 0, 0.25)
precis(data.frame(sim_p))

m6.6 <- quap(
  alist(
    h1 ~ dnorm(mu, sigma), 
    mu <- h0*p,
    p ~ dnorm(0, 0.25),
    sigma ~ dexp(1)
  ), data = d
)
precis(m6.6)

m6.7 <- quap(
  alist(
    h1 ~ dnorm(mu, sigma), 
    mu <- h0*p,
    p <- a + bt*treatment + bf*fungus,
    a ~ dlnorm(0, 0.2), 
    bt ~ dnorm(0,0.5), 
    bf ~ dnorm(0,0.5),
    sigma ~ dexp(1)
  ), data = d
)
precis(m6.7)
#the treatment is showing no effect on growth, the fungus is associated with decrease in growth
#The fungus is a consequence of the treatment

#to measure the effect of the treatment on plant growth we should remove fungus b/c fungus growth is a 
#post-treatment effect
m6.8 <- quap(
  alist(
    h1 ~ dnorm(mu, sigma), 
    mu <- h0*p,
    p <- a + bt*treatment,
    a ~ dlnorm(0, 0.2), 
    bt ~ dnorm(0,0.5), 
    sigma ~ dexp(1)
  ), data = d
)
precis(m6.8)

set.seed(11)
WAIC(m6.7)

set.seed(77)
compare(m6.6, m6.7, m6.8)

set.seed(91)

waic_m6.7 <- WAIC(m6.7, pointwise = TRUE)$WAIC
waic_m6.8 <- WAIC(m6.8, pointwise = TRUE)$WAIC
n <- length(waic_m6.7)
diff_m6.7_m6.8 <- waic_m6.7 - waic_m6.8

sqrt(n * var(diff_m6.7_m6.8))

40.0 + c(-1, 1) * 10.4*2.6

plot(compare(m6.6, m6.7, m6.8))


# model 8 is actually the correct model because we don't want fungus in the model, 
# we don't want any post treatment effects aka fungus in the model
# this shows how WAIC should not be used for causal inference 

set.seed(92)
waic_m6.6 <- WAIC(m6.6, pointwise = TRUE)$WAIC
diff_m6.6_m6.8 <- waic_m6.6 - waic_m6.8
sqrt(n*var(diff_m6.6_m6.8))

set.seed(93)
compare(m6.6, m6.7, m6.8)@dSE


data("WaffleDivorce")
d <- WaffleDivorce

# standardize the variables
d$D <- standardize(d$Divorce)
d$M <- standardize(d$Marriage)
d$A <- standardize(d$MedianAgeMarriage)

sd(d$MedianAgeMarriage)

#mode for Age
m5.1 <- quap(
  alist(
    D ~ dnorm(mu, sigma), 
    mu <- a + bA * A, 
    a ~ dnorm(0,0.2), 
    bA ~ dnorm(0,0.5), 
    sigma ~ exp(1)
  ), data = d
)


#model for marriage rates
m5.2 <- quap(
  alist(
    D ~ dnorm(mu, sigma), 
    mu <- a + bM * M, 
    a ~ dnorm(0,0.2), 
    bM ~ dnorm(0,0.5), 
    sigma ~ exp(1)
  ), data = d
)


m5.3 <- quap(
  alist(
    D ~ dnorm(mu, sigma), 
    mu <- a + bM*M + bA*A,
    a ~ dnorm(0,0.2), 
    bM ~ dnorm(0,0.5), 
    bA ~ dnorm(0,0.5),
    sigma ~ exp(1)
  ), data = d
)

set.seed(24071847)
compare(m5.1, m5.2, m5.3)

set.seed(24071847)
PSIS_m5.3 <- PSIS(m5.3, pointwise = TRUE)
set.seed(24071847)
WAIC_m5.3 <- WAIC(m5.3, pointwise = TRUE)
plot(PSIS_m5.3$k, WAIC_m5.3$penalty, xlab = "PSIS Pareto k", 
     ylab = "WAIC penatly", col=rangi2, lwd = 2)


m5.3t <- quap(
  alist(
    D ~ dstudent(2, mu, sigma), 
    mu <- a + bM*M + bA*A, 
    a ~ dnorm(0, 0.2), 
    bM ~ dnorm(0, 0.5), 
    bA ~ dnorm(0, 0.5), 
    sigma ~ dexp(1)
  ), data = d
)


precis(m5.3)
precis(m5.3t)

compare(m5.3, m5.3t)


