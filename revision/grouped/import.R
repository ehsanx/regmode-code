# Optional archive audit and import from the original private ZIP. Run at repository root.
# Check exact bytes before reading R objects. Never copy logs, checkpoints or patient data.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L)
src <- normalizePath(args[1],mustWork=TRUE)
out <- args[2]
source("revision/R/00_common.R")
stopifnot(sha256_file(src)=="8d5e5f0e4a8d43b90260688d33d4301d61be2fa4ac7790f1f3cdc594143fce8d")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
stopifnot(!length(list.files(out)))
readfile <- function(name) {
  f <- unz(src,name,open="rb"); on.exit(close(f))
  readBin(f,"raw",n=10000000)
}
gettab <- function(key) read.csv(text=rawToChar(readfile(paste0("results/",key,".csv"))))
chunks <- gettab("chunks")
stopifnot(nrow(chunks)==32, !anyDuplicated(chunks$file))
meta <- gettab("manifest")
parts <- lapply(seq_len(nrow(chunks)),function(i){
  raw <- readfile(paste0("full/",chunks$file[i]))
  tmp <- tempfile(); on.exit(unlink(tmp))
  writeBin(raw,tmp)
  stopifnot(sha256_file(tmp)==chunks$sha256[i])
  part <- readRDS(tmp)
  stopifnot(!part$smoke,part$task==chunks$task[i],part$meta$release==meta$release,
            part$meta$code==meta$code,part$meta$r==gettab("versions")$observed[1],
            all(unname(part$meta$packages)==gettab("versions")$observed[-1]))
  part$records
})
records <- gettab("records")
stopifnot(isTRUE(all.equal(do.call(rbind,parts),records,check.attributes=FALSE,tolerance=1e-14)))
records$elapsed <- NULL
write_csv_gz(records,file.path(out,"records.csv.gz"))
write_csv_plain(chunks[c("task","file","sha256")],file.path(out,"chunks.csv"))
for(key in c("manifest","versions","armA_vs_archive","armA_coverage_check","interaction","ratio_interaction",
             "diagnostic_interactions","paired_coverage_contrasts","performance_by_arm","paired_diagnostics",
             "diagnostics_by_arm","paired_ratio_contrasts"))
  writeBin(readfile(paste0("results/",key,".csv")),file.path(out,paste0(key,".csv")))
cat("Verified the source archive, 32 SHA-256 hashes, full records and software metadata.\n")
