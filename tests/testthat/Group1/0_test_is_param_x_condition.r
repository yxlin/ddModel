# q(save = "no")
cat("\n\n-------------------- Generate model 0 --------------------")
rm(list = ls())
pkg <- c("ddModel", "ggdmcModel")
suppressPackageStartupMessages(tmp <- sapply(pkg, require, character.only = TRUE))

p_map <- list(a = "1", v = "S", z = "1", d = "1", sz = "1", sv = "1", t0 = "1", st0 = "1")
factors <- list(S = c("s1", "s2"))
parameter_M <- ggdmcModel::bind_condition2parameters_r(p_map, factors)
parameter_M

res0 <- ggdmcModel::is_core_parameter_x_condition(p_map, factors)
res1 <- ggdmcModel::is_parameter_x_condition(p_map, factors)
names(res0) <- sort(names(p_map))
names(res1) <- parameter_M
print(res0)
print(res1)
