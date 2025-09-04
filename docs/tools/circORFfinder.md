## circORF finder (Backward + Forward passes; infinite-ORF aware; backsplice coordinates)
## Version 0.1.2
## ky.hsiao
## Columns (order):
##   screen, frame, prev_stop_pos_relative, prev_stop_seq,
##   start_pos_relative, start_seq, start_pos_signed, start_pos_abs,
##   stop_seq, stop_pos_abs, stop_pos_relative,
##   orf_len_nt, aa_len, backsplice_passes,
##   orf_seq, aa_seq

circORFfinder_BF <- function(seq.in, copies = 9L) {
  STOP_SET <- c("TAA","TAG","TGA")

  clean_seq <- function(s) { s <- toupper(gsub("\\s+","", s)); gsub("[^ACGT]", "N", s) }
  codon_at  <- function(s, pos) substr(s, pos, pos + 2)
  mod1      <- function(p, L) ((p - 1L) %% L) + 1L
  copy_num  <- function(idx, L) ((idx - 1L) %/% L) + 1L

  dna_to_aa <- local({
    tbl <- c(
      "TTT"="F","TTC"="F","TTA"="L","TTG"="L","TCT"="S","TCC"="S","TCA"="S","TCG"="S",
      "TAT"="Y","TAC"="Y","TAA"="*","TAG"="*","TGT"="C","TGC"="C","TGA"="*","TGG"="W",
      "CTT"="L","CTC"="L","CTA"="L","CTG"="L","CCT"="P","CCC"="P","CCA"="P","CCG"="P",
      "CAT"="H","CAC"="H","CAA"="Q","CAG"="Q","CGT"="R","CGC"="R","CGA"="R","CGG"="R",
      "ATT"="I","ATC"="I","ATA"="I","ATG"="M","ACT"="T","ACC"="T","ACA"="T","ACG"="T",
      "AAT"="N","AAC"="N","AAA"="K","AAG"="K","AGT"="S","AGC"="S","AGA"="R","AGG"="R",
      "GTT"="V","GTC"="V","GTA"="V","GTG"="V","GCT"="A","GCC"="A","GCA"="A","GCG"="A",
      "GAT"="D","GAC"="D","GAA"="E","GAG"="E","GGT"="G","GGC"="G","GGA"="G","GGG"="G"
    )
    function(dna) {
      n <- nchar(dna); if (n < 3) return("")
      cod <- substring(dna, seq(1, n-2, 3), seq(3, n, 3))
      aa  <- unname(tbl[cod]); aa[is.na(aa)] <- "X"; paste0(aa, collapse = "")
    }
  })

  # prep
  seq0 <- clean_seq(seq.in); L <- nchar(seq0); if (L < 3) stop("Sequence must be ? 3 nt.")
  if (copies < 5L) copies <- 5L
  seq_ext <- paste0(strrep(seq0, copies), substr(seq0, 1, 2))
  center_copy_start <- (copies %/% 2L) * L
  pos1L <- seq_len(L)
  seq0_ext3 <- paste0(seq0, substr(seq0, 1, 2))
  cod0 <- substring(seq0_ext3, pos1L, pos1L + 2)
  laps_to_search <- if (L %% 3L == 0L) 1L else 3L
  max_nt <- laps_to_search * L
  max_steps <- ceiling(max_nt / 3L)

  # ---------- Backward pass (B): stop-anchored ----------
  B_rows <- list()
  is_stop <- cod0 %in% STOP_SET
  if (any(is_stop)) {
    stop_pos_abs_vec <- pos1L[is_stop]
    stop_seq_vec     <- cod0[is_stop]
    stop_frame_vec   <- ((stop_pos_abs_vec - 1L) %% 3L) + 1L

    for (i in seq_along(stop_pos_abs_vec)) {
      stop_pos_abs <- stop_pos_abs_vec[i]; stop_seq <- stop_seq_vec[i]; frame0 <- stop_frame_vec[i]
      s_idx <- center_copy_start + stop_pos_abs

      # prev in-frame stop (limit to ? max_steps codons backward)
      prev_idx <- NA_integer_; pos <- s_idx - 3L; steps <- 0L
      while (steps < max_steps) {
        if (codon_at(seq_ext, pos) %in% STOP_SET) { prev_idx <- pos; break }
        pos <- pos - 3L; steps <- steps + 1L
      }
      prev_stop_seq     <- if (is.na(prev_idx)) NA_character_ else codon_at(seq_ext, prev_idx)
      prev_stop_pos_abs <- if (is.na(prev_idx)) NA_integer_    else mod1(prev_idx, L)

      # nearest ATG after prev-stop and before this stop
      atg_idx <- NA_integer_
      if (!is.na(prev_idx)) {
        pos <- prev_idx + 3L; steps <- 0L
        while (pos <= s_idx && steps <= max_steps) {
          if (codon_at(seq_ext, pos) == "ATG") { atg_idx <- pos; break }
          pos <- pos + 3L; steps <- steps + 1L
        }
      }
      if (is.na(atg_idx)) next  # no start for this stop

      # build ORF (ATG..STOP)
      pos <- atg_idx; buf <- character()
      repeat { buf <- c(buf, codon_at(seq_ext, pos)); if (pos == s_idx) break; pos <- pos + 3L }
      orf_seq <- paste0(buf, collapse = ""); nnt <- nchar(orf_seq)
      aa_seq  <- dna_to_aa(orf_seq); aa_len <- (nnt/3L) - 1L

      # backsplice crossings via copy boundaries actually traversed
      backsplice_passes <- copy_num(s_idx, L) - copy_num(atg_idx, L)

      # signed/relative coords (relative to STOP)
      signed_vs_stop <- function(p_abs) if (is.na(p_abs)) NA_integer_ else if (p_abs <= stop_pos_abs) p_abs else p_abs - (L + 1L)
      start_pos_abs    <- mod1(atg_idx, L)
      start_pos_signed <- signed_vs_stop(start_pos_abs)
      prev_stop_signed <- signed_vs_stop(prev_stop_pos_abs)
      start_pos_relative     <- start_pos_signed    - backsplice_passes * L
      prev_stop_pos_relative <- prev_stop_signed    - backsplice_passes * L

      B_rows[[length(B_rows)+1L]] <- data.frame(
        screen="B", frame=frame0,
        prev_stop_pos_relative=prev_stop_pos_relative, prev_stop_seq=prev_stop_seq,
        start_pos_relative=start_pos_relative, start_seq="ATG",
        start_pos_signed=start_pos_signed, start_pos_abs=start_pos_abs,
        stop_seq=stop_seq, stop_pos_abs=as.character(stop_pos_abs), stop_pos_relative="-",
        orf_len_nt=nnt, aa_len=aa_len, backsplice_passes=backsplice_passes,
        orf_seq=orf_seq, aa_seq=aa_seq, stringsAsFactors=FALSE
      )
    }
  }

  B_tab <- if (length(B_rows)) do.call(rbind, B_rows) else
    data.frame(screen=character(), frame=integer(),
               prev_stop_pos_relative=character(), prev_stop_seq=character(),
               start_pos_relative=integer(), start_seq=character(),
               start_pos_signed=integer(), start_pos_abs=integer(),
               stop_seq=character(), stop_pos_abs=character(), stop_pos_relative=character(),
               orf_len_nt=double(), aa_len=double(), backsplice_passes=integer(),
               orf_seq=character(), aa_seq=character(), stringsAsFactors=FALSE)

  used_atg_abs <- unique(B_tab$start_pos_abs)

  # ---------- Forward pass (F): start-anchored ----------
  F_rows <- list()
  is_atg <- cod0 == "ATG"
  atg_pos_unused <- setdiff(pos1L[is_atg], used_atg_abs)

  if (length(atg_pos_unused)) {
    for (a_pos in atg_pos_unused) {
      a_idx  <- center_copy_start + a_pos
      frameA <- ((a_pos - 1L) %% 3L) + 1L

      # scan forward up to max_nt (1 lap if L%%3==0 else 3 laps)
      pos <- a_idx; traveled <- 0L; stop_hit <- FALSE
      stop_idx <- NA_integer_; stop_seq_found <- NA_character_
      while (traveled < max_nt) {
        cod <- codon_at(seq_ext, pos)
        if (traveled > 0L && cod %in% STOP_SET) { stop_hit <- TRUE; stop_idx <- pos; stop_seq_found <- cod; break }
        pos <- pos + 3L; traveled <- traveled + 3L
      }

      if (stop_hit) {
        # finite forward ORF
        pos <- a_idx; buf <- character()
        repeat { buf <- c(buf, codon_at(seq_ext, pos)); if (pos == stop_idx) break; pos <- pos + 3L }
        orf_seq <- paste0(buf, collapse = ""); nnt <- nchar(orf_seq)
        aa_seq  <- dna_to_aa(orf_seq); aa_len <- (nnt/3L) - 1L

        backsplice_passes <- copy_num(stop_idx, L) - copy_num(a_idx, L)
        stop_pos_abs <- mod1(stop_idx, L)
        stop_pos_relative <- stop_pos_abs + backsplice_passes * L

        F_rows[[length(F_rows)+1L]] <- data.frame(
          screen="F", frame=frameA,
          prev_stop_pos_relative="-", prev_stop_seq="-",
          start_pos_relative=NA, start_seq="ATG",
          start_pos_signed=NA, start_pos_abs=a_pos,
          stop_seq=stop_seq_found, stop_pos_abs=as.character(stop_pos_abs),
          stop_pos_relative=as.character(stop_pos_relative),
          orf_len_nt=nnt, aa_len=aa_len, backsplice_passes=backsplice_passes,
          orf_seq=orf_seq, aa_seq=aa_seq, stringsAsFactors=FALSE
        )
      } else {
        # INFINITE (no stop within up to 3 laps)
        # preview: first 30 nt / 10 aa of translation from start
        nt30 <- substring(seq_ext, a_idx, a_idx + 30L - 1L)
        aa10 <- dna_to_aa(nt30)

        F_rows[[length(F_rows)+1L]] <- data.frame(
          screen="F", frame=frameA,
          prev_stop_pos_relative="-", prev_stop_seq="-",
          start_pos_relative=NA, start_seq="ATG",
          start_pos_signed=NA, start_pos_abs=a_pos,
          stop_seq="INF", stop_pos_abs="INF", stop_pos_relative="INF",
          orf_len_nt=Inf, aa_len=Inf, backsplice_passes=NA_integer_,
          orf_seq=nt30, aa_seq=substr(aa10, 1, 10), stringsAsFactors=FALSE
        )
      }
    }
  }

  F_tab <- if (length(F_rows)) do.call(rbind, F_rows) else
    data.frame(screen=character(), frame=integer(),
               prev_stop_pos_relative=character(), prev_stop_seq=character(),
               start_pos_relative=integer(), start_seq=character(),
               start_pos_signed=integer(), start_pos_abs=integer(),
               stop_seq=character(), stop_pos_abs=character(), stop_pos_relative=character(),
               orf_len_nt=double(), aa_len=double(), backsplice_passes=integer(),
               orf_seq=character(), aa_seq=character(), stringsAsFactors=FALSE)

  # unify + sort (finite first by length desc)
  out <- rbind(B_tab, F_tab)
  finite_mask <- is.finite(out$orf_len_nt)
  o <- order(!finite_mask, -replace(out$orf_len_nt, !finite_mask, 0),
             out$screen, out$frame, out$start_pos_abs, suppressWarnings(as.integer(out$stop_pos_abs)))
  out[o, ]
}
