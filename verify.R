# Outcome verification study | companion checks for Step3.15-R0
# Run with Rscript --vanilla from the repository root. See README.md.
# No downloads, no participant output. Only --excel runs the full analysis.
# OpenAI ChatGPT assisted with code and testing.
must <- function(ok, msg) if (!isTRUE(ok)) stop(msg, call. = FALSE)
core <- "reproduce.R"
verify_files <- function() {
  must("sha256sum" %in% getNamespaceExports("tools"),
       "Use an R build providing tools::sha256sum (tested in R 4.5.0).")
  wanted <- c(".gitattributes", ".gitignore", "DATA.md", "DECISIONS.md",
              "ENVIRONMENT.md", "README.md", "REFERENCE.csv", "RESULTS_MAP.csv",
              core, "verify.R")
  meta <- c("LICENSE","CITATION.cff")
  present <- list.files(".",all.files=TRUE,no..=TRUE)
  # Both metadata files must be present in a release. No preview can masquerade as one.
  if(any(meta %in% present)){
    must(all(meta %in% present),"Incomplete license/citation pair.")
    wanted <- c(wanted,meta)
    message("Release metadata present. Check attribution and authorization separately.")
  } else message("REVIEW ONLY. Author and license metadata are absent.")
  must(setequal(setdiff(present,".git"),c(wanted,"SHA256SUMS")),
       "Check for missing or unexpected top-level files. Use a clean checkout.")
  must(!any(nzchar(Sys.readlink(c(wanted,"SHA256SUMS")),keepNA=TRUE),na.rm=TRUE),
       "Use regular files in a clean copy.")
  must(file.exists("SHA256SUMS"), "Run from the repository root.")
  lines <- readLines("SHA256SUMS", warn = FALSE)
  nm <- substring(lines, 67L)
  must(all(grepl("^[a-f0-9]{64}  [A-Za-z0-9_.-]+$", lines)) &&
       length(nm) == length(wanted) && setequal(nm, wanted), "Unexpected checksum list.")
  must(all(file.exists(nm) & !dir.exists(nm)), "Repository files missing.")
  sum256 <- getExportedValue("tools", "sha256sum")
  matched <- unname(sum256(nm)) == substr(lines, 1L, 64L)
  must(all(matched), paste("Checksum mismatch:", paste(nm[!matched], collapse = ", ")))
  must(identical(substr(lines[match(core, nm)], 1L, 64L),
       "f7e38d342351b7da3b209db4870926bb039efe8d449183f5edad7ba51b22f9c5"),
       "Unexpected analysis version.")
  message("Checksums OK: ", length(nm), " files. This checks bytes, not authorship.")
}
input_cl01 <- function(f) {
  must(requireNamespace("readxl", quietly = TRUE), "Install readxl in advance.")
  must(file.exists(f) && !dir.exists(f) &&
       unname(tools::md5sum(f)) == "ea40468ce285c841cd10a09835cc8450",
       "Use the original extracted CL01 workbook.")
  hd <- names(readxl::read_excel(f, sheet = "Sheet1", n_max = 0, .name_repair = "minimal"))
  vars <- c("Fuga_unificado", "fuga", "grado_fuga", "fuga_alta_ingreso",
            "fecha_fuga", "diagnostico_60")
  must(all(vapply(vars, function(i) sum(hd == i, na.rm = TRUE) == 1L, logical(1))),
       "Expected unique CL01 fields.")
  types <- ifelse(hd %in% vars, "text", "skip")
  d <- readxl::read_excel(f, sheet = "Sheet1", col_types = types, .name_repair = "minimal")
  must(nrow(d)==2389L,"Check source size.")
  x <- d[d$Fuga_unificado %in% "1", ]
  u <- is.na(x$grado_fuga)
  yes <- "S\u00ed"
  # Verify the denominator and the interpretation used in the appendix.
  # Avoid a published assertion of a unique joint pattern or exact cell sizes.
  must(nrow(x)==150L && sum(u)==18L && any(!u) &&
       any(x$fuga_alta_ingreso[!u]==yes,na.rm=TRUE) &&
       any(!is.na(x$fecha_fuga)) && any(!is.na(x$fuga)) &&
       any(!is.na(x$diagnostico_60)), "Check source fields privately.")
  message("Source-field checks passed. No cross-tabulations printed. No onset or grade inferred.")
  invisible(TRUE)
}
read_tab <- function(file) utils::read.csv(file, fileEncoding = "UTF-8",
            check.names = FALSE, stringsAsFactors = FALSE)
check_manifest <- function(path) {
  # Resolve only the expected files adjacent to the manifest. Do not follow paths
  # stored inside it. An RDS file is checked as bytes and never deserialized.
  pat <- "^Step3[.]15-R0_Clinical_Manifest_([0-9]{8}_[0-9]{6})[.]csv$"
  must(file.exists(path) && grepl(pat, basename(path)), "Select a Step3.15 full-run manifest.")
  stamp <- sub(pat, "\\1", basename(path))
  root <- dirname(normalizePath(path, winslash = "/", mustWork = TRUE))
  man <- read_tab(path)
  must(identical(names(man), c("Path","Bytes","MD5")) && nrow(man) == 74L &&
       !anyNA(man) && all(man$Bytes > 0) && all(grepl("^[a-f0-9]{32}$",man$MD5)),
       "Incomplete manifest or invalid schema.")
  map <- read_tab("RESULTS_MAP.csv")
  out <- unique(unlist(strsplit(map$OutputTables[nzchar(map$OutputTables)], "|", fixed = TRUE)))
  must(length(out) == 70L && all(grepl("^[A-Za-z0-9_]+$", out)), "Output map changed.")
  ids <- c(out, "Report", "Archive", "Audit_Figures", "Run_log")
  names0 <- paste0("Step3.15-R0_Clinical_",ids,"_",stamp,".",
                   c(rep("csv",length(out)),"txt","rds","pdf","txt"))
  recorded <- basename(chartr("\\", "/", man$Path))
  must(setequal(names0,recorded), "Missing, duplicate or unexpected manifest entries.")
  man <- man[match(names0,recorded), ]
  files <- setNames(file.path(root, names0), ids)
  must(all(file.exists(files)) && all(file.size(files) == man$Bytes) &&
       all(unname(tools::md5sum(files)) == man$MD5), "Output size or MD5 mismatch.")
  load_csv <- function(name) read_tab(files[[name]])
  cohorts <- c("CL01","CL02","CL03")
  marg <- load_csv("Table1")
  must(identical(marg$Cohort, cohorts) && all(marg$Included == c(2369,771,2035)) &&
       all(marg$BC == c(126,40,133)), "Cohort denominators or reference events changed.")
  ref <- read_tab("REFERENCE.csv")
  vals <- load_csv("Table2")
  cell <- load_csv("PairedCells")
  masks <- load_csv("Masking")$Mechanism
  key <- function(z) paste(z$Cohort,z$Rule,sep = "/")
  must(nrow(ref)==22L && nrow(vals)==22L && !anyDuplicated(key(ref)) &&
       setequal(key(ref),key(vals)) && identical(names(ref),names(vals)) &&
       nrow(cell)==176L && length(unique(masks))==8L &&
       all(cell$Replicates==1000L), "Comparison grid changed.")
  vals <- vals[match(key(ref),key(vals)), ]
  getcell <- function(co,rule) {
    z <- cell[cell$Cohort==co & cell$Rule==rule, ]
    must(nrow(z)==8L && setequal(z$Mechanism,masks), "Missing paired cells.")
    z[match(masks,z$Mechanism), ]
  }
  calc <- do.call(rbind,lapply(seq_len(nrow(ref)), function(i) {
    co <- ref$Cohort[i]
    z <- getcell(co,ref$Rule[i])
    paired <- function(r) c(mean(z$Ridge-getcell(co,r)$Ridge),
                      sqrt(sum(z[[paste0("SE_",r,"_Ridge")]]^2))/8)
    c(mean(z$Ridge), paired("Random"), paired("Gate_Full0"),
      100*colMeans(z[c("Mean","Worst","AnyWrong","AgeWrong","ASAWrong","Joint")]))
  }))
  exported <- as.matrix(vals[, -(1:2)])
  archived <- as.matrix(ref[, -(1:2)])
  err <- max(abs(calc - exported),abs(exported - archived),abs(calc - archived))
  must(length(calc)==242L && is.finite(err) && err < 1e-8, "Table 2 verification failed.")
  ranks <- load_csv("GridRanks")
  ranks <- ranks[ranks$Rule=="Gate_Full0", ]
  hist <- load_csv("CL02Histogram")
  win <- load_csv("Figure4B")
  adj <- load_csv("AdjacentCL03")
  must(nrow(ranks)==2L && all(ranks$Rank[match(c("Screen","Confirm"),ranks$Stage)]==c(1,5)) &&
       sum(hist$Pools)==8000L && all(range(hist$MinimumReviews[hist$Pools>0])==c(7,20)) &&
       nrow(win)==3L && all(win$Assignments==32L) &&
       all(win$JointCount[match(c("CL03","Bridge","Day30"),win$Window)]==c(0,0,19)) &&
       nrow(adj)==3L && all(adj$FixedHits[match(29:31,adj$Days)]==c(16,19,25)),
       "Ranking, feasibility or window check failed.")
  message("Output checks OK: 74 files, 70 table names, 176 cells, 242 Table 2 values.")
  message("Maximum absolute discrepancy: ", format(err, digits=4))
  message("Gate ranks 1 and 5. CL02 minimum 7-20. CL03 joint counts 0, 0 and 19 of 32.")
}
entry <- function(args) {
  must(isTRUE(l10n_info()[["UTF-8"]]), "Start R in a UTF-8 locale.")
  must(length(args)>0L, "Specify --files, --summary, --cl01, --excel or --manifest.")
  narg <- c("--files"=1L,"--summary"=1L,"--cl01"=2L,"--excel"=5L,"--manifest"=2L)
  mode <- args[1L]
  must(mode %in% names(narg) && length(args)==narg[[mode]], "Unknown mode or wrong argument count.")
  verify_files()
  if(mode=="--files")return(invisible(NULL))
  if(mode %in% c("--cl01","--manifest")){
    path <- tolower(normalizePath(args[2L],winslash="/",mustWork=TRUE))
    here <- tolower(normalizePath(".",winslash="/",mustWork=TRUE))
    must(!startsWith(path,paste0(here,"/")),"Keep materials outside the checkout.")
  }
  if(mode=="--cl01")return(input_cl01(args[2L]))
  if(mode=="--manifest")return(check_manifest(args[2L]))
  if(mode=="--excel"){
    must(all(file.exists(args[2:4]) & !dir.exists(args[2:4])) &&
         dir.exists(args[5L]) && file.access(args[5L],2L)==0L, "Check inputs and output directory.")
    paths <- normalizePath(args[2:5], winslash="/", mustWork=TRUE)
    root <- normalizePath(".",winslash="/",mustWork=TRUE)
    must(!any(startsWith(tolower(paste0(paths,"/")),tolower(paste0(root,"/")))),
         "Keep data and outputs outside this repository.")
    must(!paths[4L] %in% dirname(paths[1:3]),"Use a separate private output directory.")
  }
  res <- source(core,local=new.env(parent=globalenv()),encoding="UTF-8")$value
  if(mode=="--summary") {
    must(is.data.frame(res) && nrow(res)==2 && identical(res$Cohort,c("CL01","CL02")) &&
         all(abs(res$D_Random_Ridge-c(0,-0.164838661))<1e-8),"Missing or changed summary.")
    message("Summary checks passed. No new simulations were run.")
  }
  invisible(NULL)
}
entry(commandArgs(trailingOnly=TRUE))
