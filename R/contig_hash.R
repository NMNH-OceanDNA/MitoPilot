#' Contig hashes: the part of a SeqID that names the contig
#'
#' The first 4 characters of the md5 of the upper-case sequence, lengthened
#' until no other contig of the same path has it. `SampleRows.contigHash()` in
#' inst/nextflow/lib/SampleRows.groovy must give the same result.
#'
#' @param sequence the sequences of one path of a sample, in contig order
#' @param taken hashes the path's other contigs already have
#' @noRd
contig_hashes <- function(sequence, taken = character(0)) {
  out <- character(length(sequence))
  for (i in seq_along(sequence)) {
    md5 <- cli::hash_md5(toupper(sequence[i]))
    h <- substring(md5, 1L, 4:32)
    out[i] <- c(h[!h %in% taken], md5)[1]
    taken <- c(taken, out[i])
  }
  out
}

#' Hash the stored contigs that have none
#' @param ID one sample, or NULL for all
#' @return number of contigs filled, invisibly
#' @noRd
fill_contig_hashes <- function(con, ID = NULL) {
  a <- DBI::dbGetQuery(con, paste(
    "SELECT ID, path, scaffold, sequence, contig_hash FROM assemblies WHERE ID IN",
    "(SELECT ID FROM assemblies WHERE contig_hash IS NULL AND sequence IS NOT NULL)",
    if (!is.null(ID)) "AND ID = ?", "ORDER BY ID, path, scaffold"
  ), params = if (!is.null(ID)) list(ID))
  new <- which(is.na(a$contig_hash) & !is.na(a$sequence))
  if (!length(new)) return(invisible(0L))
  unit <- paste(a$ID, a$path)
  for (k in split(new, unit[new])) {
    a$contig_hash[k] <- contig_hashes(a$sequence[k], stats::na.omit(a$contig_hash[unit == unit[k[1]]]))
  }
  DBI::dbExecute(con, "UPDATE assemblies SET contig_hash = ? WHERE ID = ? AND path = ? AND scaffold = ?",
                 params = list(a$contig_hash[new], a$ID[new], a$path[new], a$scaffold[new]))
  invisible(length(new))
}
