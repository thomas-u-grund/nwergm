.libPaths(c("/private/tmp/claude-501/-Users-tgrund-FILES-NEW-SOFTWARE-nwcommands/adf7c246-3890-4721-b70b-15df7dbad5c9/scratchpad/rlib", .libPaths())); suppressMessages(library(ergmito))
nets <- lapply(1:20, function(k) as.matrix(read.csv(sprintf("/private/tmp/claude-501/-Users-tgrund-FILES-NEW-SOFTWARE-nwcommands/adf7c246-3890-4721-b70b-15df7dbad5c9/scratchpad/gap_nwergm/cscripts/ref/ergmito/ito_%d.csv",k))))
f <- ergmito(nets ~ edges + mutual)
print(coef(f)); print(sqrt(diag(vcov(f)))); print(logLik(f))
