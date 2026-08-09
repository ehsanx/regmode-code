.sl_pkg_map <- c(
  SL.mean = NA, SL.glm = NA, SL.step = NA, SL.stepAIC = NA, SL.bayesglm = NA,
  SL.glm.interaction = NA,
  SL.glmnet = "glmnet", SL.earth = "earth", SL.ranger = "ranger",
  SL.randomForest = "randomForest", SL.xgboost = "xgboost", SL.gam = "gam",
  SL.hal9001 = "hal9001", SL.nnet = "nnet",

  tmle.SL.dbarts2 = "dbarts", tmle.SL.dbarts.k.5 = "dbarts", SL.dbarts = "dbarts"
)

regmode_deps <- function(sl_lib = Sys.getenv("REGMODE_SL_LIB",
                 "SL.mean,SL.glm,SL.glmnet,SL.earth,SL.ranger,tmle.SL.dbarts2")) {
  learners <- trimws(strsplit(sl_lib, ",")[[1]])
  unknown  <- setdiff(learners, names(.sl_pkg_map))
  lp <- unname(.sl_pkg_map[intersect(learners, names(.sl_pkg_map))])
  list(packages = unique(c("tmle", "SuperLearner", "MatchIt", lp[!is.na(lp)])),
       unknown_learners = unknown)
}
