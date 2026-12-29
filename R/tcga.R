.gdc_base_url <- "https://api.gdc.cancer.gov"

.gdc_get_projects <- function() {
  resp <- request(paste0(.gdc_base_url, "/projects")) |>
    req_url_query(size = 1000L, fields = "project_id", format = "json") |>
    req_retry(max_tries = 3L) |>
    req_timeout(60) |>
    req_perform()

  parsed <- fromJSON(resp_body_string(resp), simplifyDataFrame = TRUE)
  hits <- parsed$data$hits
  if (is.null(hits) || !is.data.frame(hits) || nrow(hits) == 0L || !"project_id" %in% names(hits)) {
    stop("Failed to retrieve project IDs from the GDC API.", call. = FALSE)
  }

  as.character(hits$project_id)
}

.build_gdc_files_filter <- function(project) {
  list(
    op = "and",
    content = list(
      list(
        op = "in",
        content = list(
          field = "cases.project.project_id",
          value = as.list(as.character(project))
        )
      ),
      list(
        op = "in",
        content = list(
          field = "files.data_category",
          value = list("Simple Nucleotide Variation")
        )
      ),
      list(
        op = "in",
        content = list(
          field = "files.data_type",
          value = list("Masked Somatic Mutation")
        )
      ),
      list(
        op = "in",
        content = list(
          field = "files.analysis.workflow_type",
          value = list("Aliquot Ensemble Somatic Variant Merging and Masking")
        )
      ),
      list(
        op = "in",
        content = list(
          field = "files.access",
          value = list("open")
        )
      )
    )
  )
}

.gdc_query_maf_files <- function(project) {
  filters <- .build_gdc_files_filter(project)
  from <- 0L
  size <- 10000L
  all_hits <- list()

  repeat {
    resp <- request(paste0(.gdc_base_url, "/files")) |>
      req_body_json(list(
        filters = filters,
        fields = "file_id,file_name,md5sum,file_size",
        format = "JSON",
        size = size,
        from = from
      )) |>
      req_retry(max_tries = 3L) |>
      req_timeout(120) |>
      req_perform()

    parsed <- fromJSON(resp_body_string(resp), simplifyDataFrame = TRUE)
    hits <- parsed$data$hits
    if (!is.null(hits) && is.data.frame(hits) && nrow(hits) > 0L) {
      all_hits[[length(all_hits) + 1L]] <- hits[, c("file_id", "file_name", "md5sum", "file_size"), drop = FALSE]
    }

    pagination <- parsed$data$pagination
    count <- if (!is.null(pagination$count)) as.integer(pagination$count) else 0L
    total <- if (!is.null(pagination$total)) as.integer(pagination$total) else 0L
    from <- from + count
    if (count == 0L || from >= total) {
      break
    }
  }

  if (length(all_hits) == 0L) {
    stop(
      sprintf(
        "No open-access Masked Somatic Mutation MAF files found in GDC for project(s): %s",
        paste(project, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  manifest <- do.call(rbind, all_hits)
  manifest <- manifest[!duplicated(manifest$file_id), , drop = FALSE]
  manifest <- manifest[order(manifest$file_id), , drop = FALSE]
  rownames(manifest) <- NULL
  manifest
}

.gdc_manifest_hash <- function(manifest) {
  tf <- tempfile("cbn2path_manifest_")
  on.exit(unlink(tf), add = TRUE)
  writeLines(paste(manifest$file_id, manifest$md5sum, sep = ":"), con = tf)
  unname(md5sum(tf))
}

.get_gdc_cache <- function() {
  tryCatch(
    BiocFileCache(R_user_dir("CBN2Path", which = "cache"), ask = FALSE),
    error = function(e) {
      BiocFileCache(file.path(tempdir(), "CBN2Path_cache"), ask = FALSE)
    }
  )
}

.gdc_download_maf_files <- function(manifest, dest_dir, chunk_size = 200L) {
  n <- nrow(manifest)
  indices <- split(seq_len(n), ceiling(seq_len(n) / chunk_size))
  maf_paths <- character(0L)

  for (idx in seq_along(indices)) {
    chunk_manifest <- manifest[indices[[idx]], , drop = FALSE]
    chunk_dir <- file.path(dest_dir, paste0("chunk_", idx))
    dir.create(chunk_dir, recursive = TRUE, showWarnings = FALSE)

    if (nrow(chunk_manifest) == 1L) {
      target_path <- file.path(
        chunk_dir,
        chunk_manifest$file_id[1L],
        chunk_manifest$file_name[1L]
      )
      dir.create(dirname(target_path), recursive = TRUE, showWarnings = FALSE)
      request(paste0(.gdc_base_url, "/data")) |>
        req_body_json(list(ids = list(chunk_manifest$file_id[1L]))) |>
        req_retry(max_tries = 3L) |>
        req_timeout(300) |>
        req_perform(path = target_path)
    } else {
      tar_path <- file.path(dest_dir, paste0("chunk_", idx, ".tar.gz"))
      request(paste0(.gdc_base_url, "/data")) |>
        req_body_json(list(ids = as.list(chunk_manifest$file_id))) |>
        req_retry(max_tries = 3L) |>
        req_timeout(300) |>
        req_perform(path = tar_path)

      status <- untar(tar_path, exdir = chunk_dir)
      unlink(tar_path)
      if (!identical(as.integer(status), 0L)) {
        stop(
          sprintf("Failed to extract GDC archive for chunk %d (exit status %s).", idx, status),
          call. = FALSE
        )
      }
    }

    for (i in seq_len(nrow(chunk_manifest))) {
      fpath <- file.path(
        chunk_dir,
        chunk_manifest$file_id[i],
        chunk_manifest$file_name[i]
      )
      if (!file.exists(fpath)) {
        stop(
          sprintf("Expected GDC MAF file not found after download: %s", chunk_manifest$file_name[i]),
          call. = FALSE
        )
      }
      actual_md5 <- unname(md5sum(fpath))
      if (!identical(actual_md5, chunk_manifest$md5sum[i])) {
        stop(
          sprintf(
            "MD5 checksum mismatch for GDC file %s (expected %s, got %s).",
            chunk_manifest$file_name[i],
            chunk_manifest$md5sum[i],
            actual_md5
          ),
          call. = FALSE
        )
      }
      maf_paths <- c(maf_paths, fpath)
    }
  }

  maf_paths
}

.read_gdc_maf_file <- function(path) {
  con <- gzfile(path, "rt")
  on.exit(close(con), add = TRUE)
  lines <- readLines(con, warn = FALSE)
  lines <- lines[!startsWith(lines, "#")]
  if (length(lines) <= 1L) {
    return(NULL)
  }

  header <- strsplit(lines[1L], "\t", fixed = TRUE)[[1L]]
  known_char_cols <- c(
    "Hugo_Symbol",
    "Variant_Classification",
    "Variant_Type",
    "Reference_Allele",
    "Tumor_Seq_Allele1",
    "Tumor_Seq_Allele2",
    "Allele",
    "Tumor_Sample_Barcode",
    "Matched_Norm_Sample_Barcode",
    "Tumor_Sample_UUID",
    "SOMATIC",
    "PUBMED",
    "miRNA",
    "PHENO"
  )
  char_cols <- intersect(known_char_cols, header)
  col_classes <- if (length(char_cols) > 0L) {
    setNames(rep("character", length(char_cols)), char_cols)
  } else {
    NA
  }

  df <- read.delim(
    text = paste(lines, collapse = "\n"),
    sep = "\t",
    header = TRUE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE,
    check.names = FALSE,
    colClasses = col_classes
  )
  if (nrow(df) == 0L) {
    return(NULL)
  }
  df
}

.rbind_maf_tables <- function(dfs) {
  dfs <- Filter(Negate(is.null), dfs)
  if (length(dfs) == 0L) {
    return(data.frame())
  }
  if (length(dfs) == 1L) {
    out <- dfs[[1L]]
    rownames(out) <- NULL
    return(out)
  }

  ref_cols <- names(dfs[[1L]])
  same_schema <- all(vapply(dfs, function(d) identical(names(d), ref_cols), logical(1L)))
  if (same_schema) {
    out <- do.call(rbind, dfs)
  } else {
    all_cols <- unique(unlist(lapply(dfs, names), use.names = FALSE))
    aligned <- lapply(dfs, function(d) {
      missing_cols <- setdiff(all_cols, names(d))
      for (col in missing_cols) {
        d[[col]] <- NA
      }
      d[, all_cols, drop = FALSE]
    })
    out <- do.call(rbind, aligned)
  }

  rownames(out) <- NULL
  out
}

#' Get Raw TCGA Data
#'
#' @param project TCGA project ID; pass "help" to see list of all project IDs
#'
#' @return data frame of TCGA data for given project
#' @export
#'
#' @examples
#' getRawTCGAData("help")
getRawTCGAData <- function(project) {
  if (!is.character(project) || length(project) == 0L || anyNA(project) || !all(nzchar(project))) {
    stop("`project` must be a non-empty character vector without NA or empty strings.", call. = FALSE)
  }
  if (identical(project, "help")) {
    return(.gdc_get_projects())
  }

  manifest <- .gdc_query_maf_files(project)
  cache_key <- paste0(
    "gdc_maf_",
    paste(sort(unique(project)), collapse = "_"),
    "_",
    .gdc_manifest_hash(manifest)
  )
  bfc <- .get_gdc_cache()
  q <- bfcquery(bfc, cache_key, field = "rname", exact = TRUE)
  if (nrow(q) > 0L) {
    paths <- bfcpath(bfc, rids = q$rid)
    valid_paths <- paths[!is.na(paths) & file.exists(paths)]
    if (length(valid_paths) > 0L) {
      return(readRDS(valid_paths[length(valid_paths)]))
    }
  }

  tmp_dir <- tempfile("cbn2path_gdc_")
  dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  maf_files <- .gdc_download_maf_files(manifest, tmp_dir)
  maf <- .rbind_maf_tables(lapply(maf_files, .read_gdc_maf_file))

  cache_path <- bfcnew(bfc, rname = cache_key, ext = ".rds")
  saveRDS(maf, cache_path)
  maf
}

#' Generate TCGA Genotype Matrix
#'
#' @param rawData Raw TCGA data generated using `getRawTCGAData`
#' @param genes Genes to generate genotype matrix on
#'
#' @return A genotype matrix where each row is a patient and each column is a gene
#' @export
#'
#' @examples
#' generateTCGAMatrix(rawData = data.frame())
#' # generateTCGAMatrix()
generateTCGAMatrix <- function(rawData=suppressMessages(getRawTCGAData("TCGA-BLCA")), genes=c("TP53","ARID1A","KDM6A","PIK3CA","RB1","EP300","FGFR3","CREBBP","STAG2","ATM")) {
  mutantRows = list()
  for (gene in genes) {
    rows = rawData[rawData$Hugo_Symbol == gene,]
    rows = rows[rows$Variant_Classification %in% c("Missense_Mutation", "Nonsense_Mutation"),]
    mutantRows[[gene]] = rows[!duplicated(rows$Tumor_Sample_UUID),]
  }

  allIDs = unique(rawData$Tumor_Sample_UUID)

  mat = matrix(nrow = 0, ncol = length(mutantRows))
  for (id in allIDs) {
    patientV = c()
    for (rowDF in mutantRows) {
      if (id %in% rowDF$Tumor_Sample_UUID) {
        patientV = c(patientV, 1)
      } else {
        patientV = c(patientV, 0)
      }
    }
    mat = rbind(mat, patientV)
  }

  rownames(mat) = NULL
  return(mat)
}
