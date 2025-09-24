Sys.setenv("R_TESTS" = "")
## Workaround for the error,
## "cannot open file 'startup.Rs': No such file or directory" in Windows 10

pkg <- c("ddModel", "testthat", "rtdists")
suppressPackageStartupMessages(tmp <- sapply(pkg, require, character.only = TRUE))
cat("\nRunning testthat in the directory: ")
cat(getwd(), "\n")

home_dir <- "/media/yslin/Tui/01_Projects/ddModel/tests/testthat"


cat("\n================= Group 0 tests =======================\n\n")
Group0 <- "Group0"
file0 <- file.path(home_dir, Group0, "0_test_diffusion.r")
file1 <- file.path(home_dir, Group0, "1_test_pde.r")
file2 <- file.path(home_dir, Group0, "2_rfastdm.r")
test_file(file0)
test_file(file1)
test_file(file2)

cat("\n================= Group 1 tests =======================\n\n")
Group0 <- "Group1"
file0 <- file.path(home_dir, Group0, "0_test_is_param_x_condition.r")
file1 <- file.path(home_dir, Group0, "1_test_model_utils.r")
file2 <- file.path(home_dir, Group0, "2_dd_model0.r")
test_file(file0)
test_file(file1)
test_file(file2)
