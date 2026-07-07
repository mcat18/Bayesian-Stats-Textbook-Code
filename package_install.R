
#install.packages(c("coda", "mvtnorm", "devtools", "dagitty"))
#library(devtools)
#
#
#install.packages("rstan")
#
#remotes::install_github("stan-dev/cmdstanr") 
#
#devtools::install_github("rmcelreath/rethinkin1g")
#
#
#install.packages(c("coda", "mvtnorm", "devtools", "loo", "dagitty", "shape"))
#devtools::install_github("rmcelreath/rethinking")

#https://github.com/rmcelreath/rethinking/

# we recommend running this in a fresh R session or restarting your current session
install.packages("cmdstanr", repos = c('https://stan-dev.r-universe.dev', getOption("repos")))

cmdstanr::install_cmdstan()

install.packages(c("coda","mvtnorm","devtools","loo","dagitty","shape"))
devtools::install_github("rmcelreath/rethinking")

library(rethinking)
library(dplyr)
