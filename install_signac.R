setRepositories(ind = 1:3) # needed to automatically install Bioconductor dependencies
install.packages("Signac")
remotes::install_github("stuart-lab/signac", ref = "v2")
