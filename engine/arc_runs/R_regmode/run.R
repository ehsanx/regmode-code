ENGINE <- Sys.getenv("REGMODE_ENGINE", "engine")
OUT    <- Sys.getenv("REGMODE_OUT",    "output/sim")
DATA   <- Sys.getenv("REGMODE_DATA",   "data/rhc.rds")
SCEN   <- Sys.getenv("REGMODE_SCEN",   "main")
reps   <- as.integer(Sys.getenv("SIM_N_REPS", "1000"))
chunk  <- as.integer(Sys.getenv("SIM_CHUNK",  "100"))
tid    <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "1"))
cores  <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
if (is.na(cores) || cores < 1L) cores <- 1L
if (.Platform$OS.type == "windows") cores <- 1L
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

source(file.path(ENGINE, "deps.R"))
.need <- regmode_deps()$packages
.miss <- .need[!vapply(.need, requireNamespace, logical(1), quietly = TRUE)]
if (length(.miss))
  stop("missing R packages for SL library '", Sys.getenv("REGMODE_SL_LIB"), "': ",
       paste(.miss, collapse = ", "),
       ". Run `Rscript engine/install_deps.R` once before submitting.", call. = FALSE)

source(file.path(ENGINE, "regular_plasmode.R"))
source(file.path(ENGINE, "estimators.R"))
source(file.path(ENGINE, "scenarios.R"))
obj <- readRDS(DATA); rhc <- obj$data; vars <- obj$vars

cells    <- (if (identical(SCEN, "coarse")) build_coarse_scenarios()
             else if (identical(SCEN, "cf")) build_cf_scenarios()
             else build_scenarios())
ESTS     <- if (identical(SCEN, "cf")) ESTIMATORS_CF else ESTIMATORS
DO_CF    <- identical(SCEN, "cf")
n_cells  <- nrow(cells)
n_chunks <- ceiling(reps / chunk)
n_tasks  <- n_cells * n_chunks
if (tid == 1L) cat(sprintf("[grid] SCEN=%s: %d cells x %d chunks = %d tasks (set --array=1-%d)\n",
                           SCEN, n_cells, n_chunks, n_tasks, n_tasks))

.act <- Sys.getenv("SLURM_ARRAY_TASK_COUNT")
if (nzchar(.act) && as.integer(.act) != n_tasks)
  stop(sprintf("ARRAY/GRID MISMATCH: --array requests %s tasks but SCEN=%s needs %d.",
               .act, SCEN, n_tasks), call. = FALSE)
if (tid < 1 || tid > n_tasks)
  stop(sprintf("task %d out of range 1..%d", tid, n_tasks))

cell_i  <- ((tid - 1) %/% n_chunks) + 1
chunk_i <- ((tid - 1) %%  n_chunks) + 1
cell    <- cells[cell_i, ]
this_reps <- if (chunk_i < n_chunks) chunk else reps - (n_chunks - 1) * chunk

outfile <- file.path(OUT, sprintf("%s_chunk%03d.rds", cell$cell_id, chunk_i))
if (file.exists(outfile)) { cat("skip (done):", outfile, "\n"); quit(save = "no") }

seed0 <- 100000000L * cell_i + 1000000L * chunk_i
t0 <- proc.time()[3]
res <- run_cell(cell, this_reps, rhc, vars, "swang1", "death", ESTS,
                seed0 = seed0, coarsen_K = cell$coarsen_K, cores = cores, do_cf = DO_CF)
res$chunk <- chunk_i; res$secs <- proc.time()[3] - t0
res$sl_lib <- SL_LIB; res$sl_V <- SL_V; res$seed0 <- seed0; res$cores <- cores
res$sessionInfo <- utils::sessionInfo()
saveRDS(res, outfile)
tmle_na <- sum(!is.finite(res$est[, match("TMLE", res$estimators)]))
cat(sprintf("[%s chunk %d] K=%s %d reps (%d cores), truth=%.3f, TMLE NA=%d, wrkfail=%d, SLfail Q/g=%d/%d, %.0fs -> %s\n",
            cell$cell_id, chunk_i, as.character(cell$coarsen_K), this_reps, cores, res$truth, tmle_na,
            res$worker_fail, res$slQ_fail, res$slG_fail, res$secs, outfile))
