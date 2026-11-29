# Every INLA fit of the tests runs single-threaded (threads = NULL takes options(mvrem.threads)):
# INLA's results then repeat exactly, run after run. With several threads its parallel sums
# differ between identical runs (hyperparameter means by up to 0.03 on a small model), which made
# comparisons of two INLA runs (predict(method = "sample") against the refit) fail at random.
# Tests of the threads themselves set the option locally.
withr::local_options(mvrem.threads = 1L, .local_envir = teardown_env())
