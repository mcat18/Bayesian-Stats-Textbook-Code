library(rethinking)
library(dplyr)
library(dagitty)

#multicollinearity

N <- 100
set.seed(909)
height <- rnorm(N, 10, 12)
leg_prop <- runif(N, 0.4, 0.5)
leg_left <- leg_prop*height +
  rnorm(N, 0, 0.2)
leg_right <- leg_prop*height +
  rnorm(N, 0, 0.2)

d <- data.frame(height, leg_left, leg_right)

m6.1 <- quap(
  alist(
    height ~ dnorm(mu, sigma), 
    mu <- a + bl*leg_left + br*leg_right, 
    a ~ dnorm(10, 100), 
    bl ~ dnorm(2, 10), 
    br ~ dnorm(2,10), 
    sigma ~ dexp(1)
  ), data = d
)

precis(m6.1)

plot(precis(m6.1))

post <- extract.samples(m6.1)
plot(bl ~ br, post, col=col.alpha(rangi2, 0.1), pch = 16)

sum_blbr <- post$bl + post$br
dens(sum_blbr, col=rangi2, lwd=2, xlab="sum of bl and br")


m6.2 <- quap(
  alist(
    height ~ dnorm(mu, sigma), 
    mu <- a + bl*leg_left,
    a ~ dnorm(10, 100), 
    bl ~ dnorm(2, 10), 
    sigma ~ dexp(1)
  ), data = d
)

precis(m6.1)

#multicollinear milk 

data("milk")
d <- milk

d$K <- standardize(d$kcal.per.g)
d$F <- standardize(d$perc.fat)
d$L <- standardize(d$perc.lactose)

#k regressed on perc. fat
m6.3 <- quap(
  alist(
    K ~ dnorm(mu, sigma), 
    mu <- a + bF * F,
    a ~ dnorm(0, 0.2),
    bF ~ dnorm(0, 0.5), 
    sigma ~ dexp(1)
  ), data = d
)

#k regressed on perc. lactose
m6.4 <- quap(
  alist(
    K ~ dnorm(mu, sigma), 
    mu <- a + bL * L,
    a ~ dnorm(0, 0.2),
    bL ~ dnorm(0, 0.5), 
    sigma ~ dexp(1)
  ), data = d
)

precis(m6.3)
precis(m6.4)
#post. mean for fat is positive and the mean for lact. is negative

#model with both variables
m6.5 <- quap(
  alist(
    K ~ dnorm(mu, sigma), 
    mu <- a + bF*F + + bL*L, 
    a ~ dnorm(0, 0.2),
    bF ~ dnorm(0, 0.5), 
    bL ~ dnorm(0, 0.5),
    sigma ~ dexp(1)
  ), data = d
)

precis(m6.5)
#not the means are closer to zero

pairs(~ kcal.per.g + perc.fat + perc.lactose, data = d, col = rangi2)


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

plant_dag <- dagitty("dag {
                     H_0 -> H_1
                     F -> H_1
                     T -> F
                     }")

coordinates(plant_dag) <- list(x=c(H_0=0, T=2, F=1.5,H_1=1), 
                               y=c(H_0=0, T=0, F=0, H_1=0))

drawdag(plant_dag)

# data adding M (moisture)
set.seed(71)
N <- 1000
h0 <- rnorm(N, 10, 2)
treatment <- rep(0:1, each=N/2)
M <- rbern(N)
fungus <- rbinom(N, size = 1, prob = 0.5 - treatment*0.4 + 0.4*M)
h1 <- h0 + rnorm(N, 5 + 3*M)
d2 <- data.frame(h0=h0, h1=h1, treatment=treatment, fungus=fungus)


m6.7 <- quap(
  alist(
    h1 ~ dnorm(mu, sigma), 
    mu <- h0*p,
    p <- a + bt*treatment + bf*fungus,
    a ~ dlnorm(0, 0.2), 
    bt ~ dnorm(0,0.5), 
    bf ~ dnorm(0,0.5),
    sigma ~ dexp(1)
  ), data = d2
)
precis(m6.7)

m6.8 <- quap(
  alist(
    h1 ~ dnorm(mu, sigma), 
    mu <- h0*p,
    p <- a + bt*treatment,
    a ~ dlnorm(0, 0.2), 
    bt ~ dnorm(0,0.5), 
    sigma ~ dexp(1)
  ), data = d2
)
precis(m6.8)

#adding moisture caused the fungusto increase growth (not correct inference) 
#and no effect of the treatment

#Collider bias

d <- sim_happiness(seed = 1977, N_years=1000)
precis(d)

d2 <- d[d$age>17, ]
d2$A <- (d2$age - 18) / (65-18)
d2$mid <- d2$married + 1

m6.9 <- quap(
  alist(
    happiness ~ dnorm(mu, sigma), 
    mu <- a[mid] + bA*A, 
    a[mid] ~ dnorm(0,1),
    bA ~ dnorm(0,2),
    sigma ~ dexp(1)
  ), data = d2
)

precis(m6.9, depth = 2)
#age is neg. associated with happiness 


m6.10 <- quap(
  alist(
    happiness ~ dnorm(mu, sigma), 
    mu <- a + bA*A, 
    a ~ dnorm(0,1),
    bA ~ dnorm(0,2),
    sigma ~ dexp(1)
  ), data = d2
)
precis(m6.10)
#no association between age and happiness


N <- 200
b_GP <- 1
b_GC <- 0
b_PC <- 1
b_U <- 2

set.seed(1)
U <- 2*rbern(N, 0.5) - 1
G <- rnorm(N)
P <- rnorm(N, b_GP*G + b_U*U)
C <- rnorm(N, b_PC*P + b_GC*G + b_U*U)
d <- data.frame(C=C, P=P, G=G, U=U)

m6.11 <- quap(
  alist(
    C ~ dnorm(mu, sigma),
    mu <- a + b_PC*P + b_GC*G, 
    a ~ dnorm(0,1),
    c(b_PC, b_GC) ~ dnorm(0,1), 
    sigma ~ dexp(1)
  ), data = d
)
precis(m6.11)


m6.12 <- quap(
  alist(
    C ~ dnorm(mu, sigma),
    mu <- a + b_PC*P + b_GC*G + b_U*U, 
    a ~ dnorm(0,1),
    c(b_PC, b_GC, b_U) ~ dnorm(0,1), 
    sigma ~ dexp(1)
  ), data = d
)
precis(m6.12)





