# Corpus repair before tokenization: HTML, encoding damage, references,
# URLs, copyright tails, numbers and stop words. Deterministic base regex;
# every step is a named switch so a document can say exactly what was
# removed. Returns the input shape (same length, same rows) so nothing
# silently drops out of alignment: rows that fail `min_content` become ""
# and text_hypergraph() reports them as dropped documents. Every non-ASCII
# character in this file is written as a \u escape so the source is
# portable. A Perl pattern that tests for letters, digits, spaces or word
# boundaries starts with (*UCP): without it PCRE's [[:alpha:]], \d, \s and
# \b see ASCII only, so an accented letter would end a word.

#' Clean text before constructing a text hypergraph
#'
#' Repair encoding problems and remove unwanted material commonly found
#' in bibliographic and web exports. Cleaning operations include removing
#' HTML markup, citation numbers, list and section numbering, URLs,
#' DOIs, copyright notices, numbers and, optionally, stop words.
#' Individual operations can be enabled or disabled.
#'
#' The cleaned corpus retains the original number of elements or rows.
#' Texts that do not meet the `min_content` threshold are replaced with
#' empty strings. When passed to [text_hypergraph()], these documents
#' are dropped with a `hypergraphs_dropped_documents` warning.
#'
#' @param x A character vector or a data frame containing a text column.
#' @param column The name of the text column when `x` is a data frame.
#' @param html Logical. Decode HTML entities (such as `&amp;`, `&nbsp;`
#'   and `&#8217;`) and remove HTML tags. Defaults to `TRUE`.
#'   Numeric entities representing zero, UTF-16 surrogate code points
#'   (U+D800--U+DFFF) or values above U+10FFFF are replaced with the
#'   Unicode replacement character (U+FFFD), in accordance with HTML
#'   decoding rules.
#' @param encoding Logical. Repair garbled text (mojibake) caused by
#'   interpreting UTF-8 as Latin-1, such as three-character sequences
#'   representing curly apostrophes or four-character sequences
#'   representing emoji. Also normalize typographic quotation marks,
#'   dashes and non-breaking spaces to their ASCII equivalents.
#'   Defaults to `TRUE`.
#' @param citations Logical. Remove bracketed reference numbers
#'   (such as `[12]`, `[3, 4]` and `[1-5]`), leading list markers
#'   (such as `1.`, `(3)` and `a)`) and dotted section numbers
#'   (such as `3.2.1`). Defaults to `TRUE`.
#' @param urls Logical. Remove URLs, addresses beginning with `www.`,
#'   DOI strings prefixed with `doi:` and bare DOIs. Defaults to `TRUE`.
#' @param copyright Logical. Remove trailing copyright notices and
#'   the phrase "All rights reserved". Defaults to `TRUE`.
#'   A notice is removed from its last occurrence to the end of the
#'   text if this portion is shorter than `copyright_max` characters.
#'   Notices begin with a copyright symbol, or with `(c)` or the word
#'   `Copyright` followed by a year, a copyright symbol or a reference
#'   to the author or authors. Examples include `(c) 2021 Informa`,
#'   `Copyright: (c) 2020` and `Copyright the authors`. This
#'   distinguishes copyright notices from list markers such as `(c)`
#'   and ordinary sentences discussing copyright.
#' @param copyright_max Maximum length, in characters, of a trailing
#'   copyright notice. Defaults to `300`.
#' @param boilerplate Logical. Remove publisher boilerplate wherever it
#'   occurs in the text, rather than only at the end. Defaults to `FALSE`.
#'   This includes:
#'   - Publisher names: IEEE, Elsevier, Springer, Wiley, Taylor &
#'     Francis, Informa, Emerald, Routledge, SAGE, MDPI, Frontiers,
#'     Oxford and Cambridge University Press, the American Chemical
#'     Society and its Division of Chemical Education.
#'   - Company suffixes: Inc, Ltd, LLC, B.V. and GmbH.
#'   - Licensing and rights-related expressions, including "all rights
#'     reserved", "under exclusive licence", "the author(s)", "published
#'     by", "open access", "Creative Commons", CC license codes and
#'     "copyright".
#'
#'   Publisher notices vary over time. Retaining them in abstracts
#'   causes a classifier to learn patterns associated with the publisher
#'   and publication year rather than the content of the documents.
#' @param numbers Logical. Remove standalone numbers, percentages and
#'   years. Defaults to `TRUE`. Numbers attached to letters, as in
#'   `covid19`, `p53` and `covid-19`, are retained as part of the word.
#'   Because the text hypergraph tokenizer retains alphabetic tokens,
#'   numbers do not enter its vocabulary. This option therefore affects
#'   the displayed text and the `min_content` calculation.
#' @param remove Additional case-insensitive Perl regular expressions
#'   specifying text to remove. Patterns are applied after text repairs
#'   and before the `min_content` check. Use this argument, for example,
#'   to remove database-specific placeholders for missing abstracts
#'   or publisher-specific boilerplate. Defaults to `NULL`.
#' @param min_chars Minimum number of characters required to retain a
#'   word. Defaults to `0L`, imposing no minimum word length. Increasing
#'   this value removes isolated letters and short fragments left by
#'   initials, enumerations and hyphenated line breaks. For example,
#'   `min_chars = 3` retains words of at least three characters.
#'   Letters and attached digits are counted together (`p53` has three
#'   characters). Standalone numbers are handled by `numbers`.
#' @param stop_words Words to remove using case-insensitive matching at
#'   word boundaries. Defaults to `NULL`, which removes no stop words.
#'   Stop-word removal is generally handled by the `stop_words` argument
#'   of [text_hypergraph()]. Use this argument when stop words should
#'   also be removed from the displayed cleaned text.
#' @param min_content Minimum proportion of alphabetic characters among
#'   non-space characters. The proportion is calculated after text
#'   repairs but before number removal. Defaults to `0`, imposing no
#'   minimum content threshold. Reference lists and table fragments
#'   typically have low proportions of alphabetic characters. A value
#'   of `0.5` is a reasonable threshold for abstracts.
#' @return An object of the same form as `x`, containing the cleaned
#'   text. For a character vector, its length and names are preserved.
#'   For a data frame, the specified text column is replaced.
#'   Missing values (`NA`) and texts below the `min_content` threshold
#'   are replaced with empty strings (`""`).
#'   Invalid values of `x`, `column` or the cleaning switches raise a
#'   `hypergraphs_bad_input` error.
#' @examples
#' messy <- c(
#'   "1. The programme raised attainment in 2020, see section 3.2.1.",
#'   "Peer&nbsp;support <b>improved</b> outcomes [12] across schools.",
#'   "Full report at https://example.org/study.pdf and doi:10.1/x.",
#'   "Students' views shifted. (c) 2021 Informa UK Limited.",
#'   "(3) OJ No L 297, 24.11.1979, p. 1."
#' )
#' clean_text(messy)
#' clean_text(messy, min_content = 0.5)
#' clean_text(c("[No abstract available]", "A real abstract."),
#'            remove = "no abstract available")
#' @export
clean_text <- function(x, column = NULL, html = TRUE, encoding = TRUE,
                       citations = TRUE, urls = TRUE, copyright = TRUE,
                       copyright_max = 300L, boilerplate = FALSE,
                       numbers = TRUE, remove = NULL, stop_words = NULL,
                       min_chars = 0L, min_content = 0) {
  flags <- list(html = html, encoding = encoding, citations = citations,
                urls = urls, copyright = copyright, boilerplate = boilerplate,
                numbers = numbers)
  bad_flag <- names(flags)[!vapply(flags, \(f) isTRUE(f) || isFALSE(f),
                                   logical(1))]
  if (length(bad_flag) > 0L) {
    stop(errorCondition(
      sprintf("`%s` must be TRUE or FALSE", bad_flag[[1L]]),
      class = "hypergraphs_bad_input", call = NULL
    ))
  }
  .ho_require(
    "`copyright_max` must be a single positive number" =
      length(copyright_max) == 1L && is.numeric(copyright_max) &&
      copyright_max >= 1,
    "`min_content` must be a single number in [0, 1]" =
      length(min_content) == 1L && is.numeric(min_content) &&
      min_content >= 0 && min_content <= 1,
    "`stop_words` must be NULL or a character vector" =
      is.null(stop_words) || is.character(stop_words),
    "`min_chars` must be a single number >= 0" =
      length(min_chars) == 1L && is.finite(min_chars) && min_chars >= 0,
    "`remove` must be NULL or a character vector of patterns" =
      is.null(remove) || (is.character(remove) && !anyNA(remove))
  )
  if (is.data.frame(x)) {
    if (!is.character(column) || length(column) != 1L ||
        !column %in% names(x)) {
      stop(errorCondition(
        "when `x` is a data.frame, `column` must name one of its columns",
        class = "hypergraphs_bad_input", call = NULL
      ))
    }
    text <- as.character(x[[column]])
  } else {
    if (!is.character(x)) {
      stop(errorCondition(
        "`x` must be a character vector or a data.frame",
        class = "hypergraphs_bad_input", call = NULL
      ))
    }
    if (!is.null(column)) {
      stop(errorCondition(
        "`column` applies only when `x` is a data.frame",
        class = "hypergraphs_bad_input", call = NULL
      ))
    }
    text <- x
  }
  text[is.na(text)] <- ""
  .thg_check_utf8(text, names(text) %||%
                    as.character(seq_along(text)), arg = "x")

  if (isTRUE(html)) text <- .thg_clean_html(text)
  if (isTRUE(encoding)) text <- .thg_clean_encoding(text)
  if (isTRUE(urls)) text <- .thg_clean_urls(text)
  if (isTRUE(copyright)) text <- .thg_clean_copyright(text, copyright_max)
  if (isTRUE(boilerplate)) text <- .thg_clean_boilerplate(text)
  if (isTRUE(citations)) text <- .thg_clean_citations(text)
  text <- Reduce(\(acc, pattern) gsub(paste0("(?i)", pattern), " ", acc,
                                      perl = TRUE),
                 remove, text)
  # the content floor is judged before numbers go: stripping a reference's
  # dates and pages would otherwise raise its letter share
  content_ok <- if (min_content > 0) {
    .thg_content_ratio(text) >= min_content
  } else {
    rep(TRUE, length(text))
  }
  if (isTRUE(numbers)) text <- .thg_clean_numbers(text)
  if (!is.null(stop_words) && length(stop_words) > 0L) {
    text <- .thg_clean_stop_words(text, stop_words)
  }
  if (min_chars > 1L) text <- .thg_clean_short(text, min_chars)
  text <- .thg_clean_tidy(text)
  text[!content_ok] <- ""

  if (is.data.frame(x)) {
    x[[column]] <- text
    x
  } else {
    text
  }
}

.thg_clean_html <- function(text) {
  # a tag opens with a letter, "/" or "!": "p < 0.05 ... n > 40" is not one
  text <- gsub("<!--.*?-->|</?[A-Za-z][^<>]*>|<![^<>]*>", " ", text,
               perl = TRUE)
  # amp is decoded last, so "&amp;lt;" gives "&lt;" and not "<"
  named <- c(nbsp = " ", lt = "<", gt = ">", quot = "\"",
             apos = "'", ndash = "-", mdash = "-", hellip = "...",
             lsquo = "'", rsquo = "'", ldquo = "\"", rdquo = "\"", amp = "&")
  text <- Reduce(\(acc, entity) gsub(paste0("&", entity, ";"),
                                     named[[entity]], acc, fixed = TRUE),
                 names(named), text)
  decode <- function(m, base) {
    code <- strtoi(sub("^&#[xX]?", "", sub(";$", "", m)), base = base)
    # a Unicode scalar value is in range and not a UTF-16 surrogate
    # (U+D800-U+DFFF); any other code names no character and decodes to the
    # replacement character U+FFFD, as the HTML standard's numeric character
    # reference rule does
    ok <- !is.na(code) & code > 0 & code < 1114112 &
      !(code >= 55296 & code <= 57343)
    out <- rep("\ufffd", length(m))
    out[ok] <- vapply(code[ok], intToUtf8, character(1))
    out
  }
  text <- .thg_gsub_fn(text, "&#[0-9]{1,7};", \(m) decode(m, 10L))
  .thg_gsub_fn(text, "&#[xX][0-9A-Fa-f]{1,6};", \(m) decode(m, 16L))
}

# apply `fn` to every regex match (base R has no gsub with a callback)
.thg_gsub_fn <- function(text, pattern, fn) {
  hits <- gregexpr(pattern, text, perl = TRUE)
  regmatches(text, hits) <- lapply(regmatches(text, hits), \(m) {
    if (length(m) == 0L) m else fn(m)
  })
  text
}

# Characters of Windows-1252 whose byte lies in 0x80-0x9F (the euro sign,
# curly quotes, dashes, ...), as code points, in byte order; NA where the
# byte is undefined in Windows-1252.
.thg_cp1252_high <- function() {
  vapply(as.raw(0x80:0x9f), \(b) {
    ch <- iconv(rawToChar(b), from = "CP1252", to = "UTF-8")
    if (is.na(ch)) NA_integer_ else utf8ToInt(ch)
  }, integer(1L))
}

# UTF-8 text that was read as Windows-1252 or Latin-1 and written back as
# UTF-8: each byte of a multi-byte character became a character of its own
# (an emoji's four bytes give "\u00f0\u0178\u2018\u008d"). A run of such
# characters, a lead byte of a multi-byte sequence followed by continuation
# bytes, is turned back into its bytes and decoded as UTF-8; a run that does
# not decode is left as it was, so genuine accented text survives.
#
# A run whose continuation characters are all punctuation that also follows
# a word in real text (curly quotes, dashes, the ellipsis, the bullet,
# guillemets) is ambiguous: "\u00c9" + a closing quote is a capital E-acute
# before a quote, and also the garble of U+0254. Such a run is repaired only
# in a text that also holds an unambiguous run (the garble of a curly
# apostrophe or of e-acute), which shows the text was garbled.
.thg_clean_mojibake <- function(text) {
  high <- .thg_cp1252_high()
  continuation <- paste0("[\u0080-\u00bf",
                         paste(intToUtf8(stats::na.omit(high), multiple = TRUE),
                               collapse = ""), "]")
  run <- paste0("[\u00c2-\u00f4]", continuation, "{1,3}")
  hit <- grepl(run, text, perl = TRUE)
  if (!any(hit)) return(text)
  word_punct <- "[\u2018\u2019\u201c\u201d\u2013\u2014\u2026\u2022\u00ab\u00bb]"
  ambiguous <- paste0("[\u00c2-\u00f4]", word_punct, "{1,3}")
  # a text is garbled when some run is not of the ambiguous kind
  garbled <- vapply(regmatches(text[hit], gregexpr(run, text[hit],
                                                   perl = TRUE)), \(v) {
    any(!grepl(paste0("^", ambiguous, "$"), v, perl = TRUE))
  }, logical(1L))
  hit[hit] <- garbled
  if (!any(hit)) return(text)
  repair <- function(piece) {
    points <- utf8ToInt(piece)
    bytes <- ifelse(points < 256L, points, match(points, high) + 127L)
    if (anyNA(bytes)) return(piece)
    decoded <- rawToChar(as.raw(bytes))
    Encoding(decoded) <- "UTF-8"
    if (validUTF8(decoded)) decoded else piece
  }
  matches <- gregexpr(run, text[hit], perl = TRUE)
  pieces <- regmatches(text[hit], matches)
  regmatches(text[hit], matches) <- lapply(pieces, \(v) {
    vapply(v, repair, character(1L), USE.NAMES = FALSE)
  })
  text
}

.thg_clean_encoding <- function(text) {
  text <- .thg_clean_mojibake(text)
  # UTF-8 bytes of curly quotes / dashes read as Latin-1 begin with
  # a-circumflex + euro sign; the third character tells which mark it was
  # the patterns are parallel from/to vectors, not names: names are
  # native-encoded and stop matching UTF-8 text in a non-UTF-8 locale
  garble <- "\u00e2\u20ac"
  from <- c(paste0(garble, c("\u2122", "\u02dc", "\u0153", "\u009d",
                             "\u201c", "\u201d", "\u00a6")),
            "\u00c2\u00a0",            # non-breaking space garbled
            "\u00c3\u00a9",            # e-acute garbled
            "\u00ef\u00bf\u00bd",      # replacement character garbled
            # typographic quotes, dashes, ellipsis, non-breaking and
            # zero-width spaces
            "\u2018", "\u2019", "\u201a", "\u201c", "\u201d", "\u201e",
            "\u2013", "\u2014", "\u2212", "\u2026", "\u00a0", "\u202f",
            "\u200b", "\ufeff")
  to <- c("'", "'", "\"", "\"", "-", "-", "...", " ", "\u00e9", "",
          "'", "'", "'", "\"", "\"", "\"", "-", "-", "-", "...", " ", " ",
          "", "")
  Reduce(\(acc, i) gsub(from[[i]], to[[i]], acc, fixed = TRUE),
         seq_along(from), text)
}

.thg_clean_urls <- function(text) {
  # a URL runs to the next space, but sentence punctuation right before
  # that space belongs to the sentence, not the address
  ending <- "\\S+?(?=[.,;:)]*(?:\\s|$))"
  text <- gsub(paste0("(?i)\\b(?:https?://|www\\.)", ending), " ", text,
               perl = TRUE)
  text <- gsub(paste0("(?i)\\bdoi:?\\s*10\\.\\d{1,9}/", ending), " ", text,
               perl = TRUE)
  gsub(paste0("\\b10\\.\\d{4,9}/", ending), " ", text, perl = TRUE)
}

.thg_clean_copyright <- function(text, max_chars) {
  sign <- "\u00a9"
  # A notice starts at the sign, or at "(c)" or the word "Copyright" that a
  # year, the sign or "the author(s)" follows: "(c) online modules" in a
  # list and "copyright reform" in a sentence are text, not notices.
  # "Copyright (c) 2020", "Copyright: \u00a9 2020" and "\u00a9 Copyright
  # 2020" stack several marks; the run of marks before the last one is
  # taken with it, so the notice starts at its first mark.
  follows <- "(?=[\\s:]*(?:\\d{4}|\\(c\\)|%s|the\\s+authors?\\b))"
  mark <- sprintf(paste0("(?:%s|\\(c\\)", follows, "|\\bcopyright\\b",
                         follows, ")"), sign, sign, sign)
  notice <- sprintf("(?i)(?:(?:%s|\\(c\\)|\\bcopyright\\b)[\\s:]*)*%s",
                    sign, mark)
  # the LAST notice is cut, with everything after it, when what follows it
  # is at most `max_chars` characters (gregexpr() positions count
  # characters, as substr() does)
  hits <- gregexpr(notice, text, perl = TRUE)
  out <- vapply(seq_along(text), \(i) {
    starts <- hits[[i]]
    if (starts[[1L]] == -1L) return(text[[i]])
    last <- length(starts)
    end <- starts[[last]] + attr(starts, "match.length")[[last]] - 1L
    if (nchar(text[[i]]) - end > max_chars) return(text[[i]])
    paste0(substr(text[[i]], 1L, starts[[last]] - 1L), " ")
  }, character(1L))
  names(out) <- names(text)
  gsub("(?i)\\ball rights reserved\\.?", " ", out, perl = TRUE)
}

# Publisher boilerplate removed anywhere in a text by `boilerplate = TRUE`:
# names of publishers, company suffixes and the phrases of licence notices.
# Surnames that also name a publisher are matched only in the publisher's
# full name ("Taylor & Francis"), so a cited author named Taylor survives.
.thg_boilerplate_patterns <- c(
  "\\b(?:ieee|elsevier|springer(?:\\s+nature)?|john\\s+wiley(?:\\s*&\\s*sons)?|wiley(?:-blackwell)?)\\b",
  "\\btaylor\\s*(?:&|and)\\s*francis(?:\\s+group)?\\b",
  "\\b(?:informa\\s+uk(?:\\s+limited)?|emerald(?:\\s+publishing)?(?:\\s+limited)?|routledge|sage\\s+publications|mdpi|frontiers\\s+media)\\b",
  "\\b(?:oxford|cambridge)\\s+university\\s+press\\b",
  "\\bamerican\\s+chemical\\s+society\\b",
  "\\bdivision\\s+of\\s+chemical\\s+education\\b",
  "\\b(?:inc|ltd|llc|gmbh|b\\.v)\\b\\.?",
  "\\ball\\s+rights\\s+reserved\\b",
  "\\b(?:under\\s+)?exclusive\\s+licen[cs]e(?:\\s+to)?\\b",
  "\\bthe\\s+authors?\\s*(?:\\(s\\))?",
  "\\bpublished\\s+by\\b",
  "\\bopen\\s+access\\b",
  "\\bcreative\\s+commons\\b",
  "\\bcc\\s+by(?:-nc)?(?:-nd|-sa)?(?:\\s+\\d\\.\\d)?\\b",
  "\\bcopyright\\b"
)

.thg_clean_boilerplate <- function(text) {
  pattern <- paste0("(?i)(?:", paste(.thg_boilerplate_patterns,
                                     collapse = "|"), ")")
  gsub(pattern, " ", text, perl = TRUE)
}

.thg_clean_citations <- function(text) {
  # [12], [3, 4], [1-5], [12-14, 20]
  text <- gsub("\\[\\s*\\d+(?:\\s*[-,]\\s*\\d+)*\\s*\\]", " ", text,
               perl = TRUE)
  # leading list markers at the start or after sentence punctuation:
  # "1. ", "(3) ", "3) ", "a) ", "iv. "
  text <- gsub(
    "(^|[.!?;:]\\s+)(?:\\(?\\d{1,3}[.)]|\\(?[a-z][.)]|\\(?[ivx]{1,5}[.)])\\s+",
    "\\1", text, perl = TRUE
  )
  # dotted section numbers: 3.2, 3.2.1
  gsub("\\b\\d+(?:\\.\\d+)+\\b", " ", text, perl = TRUE)
}

.thg_content_ratio <- function(text) {
  compact <- gsub("(*UCP)[[:space:]]+", "", text, perl = TRUE)
  letters_n <- nchar(gsub("(*UCP)[^[:alpha:]]", "", compact, perl = TRUE))
  total <- nchar(compact)
  ifelse(total > 0L, letters_n / total, 0)
}

.thg_clean_numbers <- function(text) {
  # standalone numbers, decimals, thousands, percentages, ordinals. The
  # number is a whole token: no letter or digit on either side (a sign may
  # follow a digit, as in "10-20"), not the tail of a hyphenated word
  # ("covid-19"), and the atomic group stops the engine backtracking into a
  # digit run, so covid19, p53, abc123def and 123abc are left intact rather
  # than losing a numeric fragment
  gsub(paste0("(*UCP)(?:(?<![[:alpha:]])[-+]|(?<![[:alnum:]])",
              "(?<![[:alpha:]]-))",
              "(?>\\d+(?:[.,]\\d+)*)(?:%|st|nd|rd|th)?(?![[:alnum:]])"),
       " ", text, perl = TRUE)
}

.thg_clean_stop_words <- function(text, stop_words) {
  stop_words <- unique(tolower(stop_words))
  escaped <- gsub("([.\\\\+*?\\[^\\]$(){}=!<>|:-])", "\\\\\\1", stop_words,
                  perl = TRUE)
  # a word ends at a character that is neither a letter, a digit nor an
  # apostrophe: "p53" and "covid19" are words (see .thg_clean_numbers()),
  # so the stop word "p" must not cut "p53" down to "53"
  pattern <- sprintf("(*UCP)(?i)(?<![[:alnum:]'])(?:%s)(?![[:alnum:]'])",
                     paste(escaped, collapse = "|"))
  gsub(pattern, " ", text, perl = TRUE)
}

# Drop whole words shorter than `min_chars`, at the same word boundaries the
# stop-word remover uses so an apostrophe never splits a word in half and a
# letter joined to digits is one word ("p53" is three characters, not the
# word "p" before a number). A run of digits alone is a number, not a word,
# and is left to `numbers`.
.thg_clean_short <- function(text, min_chars) {
  pattern <- sprintf(paste0(
    "(*UCP)(?<![[:alnum:]'])(?=[[:alnum:]']*[[:alpha:]])",
    "[[:alnum:]']{1,%d}(?![[:alnum:]'])"),
    as.integer(min_chars) - 1L)
  text <- gsub(pattern, " ", text, perl = TRUE)
  # Removing "J. N." leaves its periods behind; collapse the run. Scoped to
  # this path so text cleaned without `min_chars` is unchanged.
  gsub("(?:\\s*\\.){2,}", ".", text, perl = TRUE)
}

.thg_clean_tidy <- function(text) {
  text <- gsub("\\s+([,.;:!?])", "\\1", text, perl = TRUE)
  text <- gsub("\\(\\s*\\)|\\[\\s*\\]", " ", text, perl = TRUE)
  text <- gsub("(?:\\s*[,;:]\\s*){2,}", ", ", text, perl = TRUE)
  text <- gsub(",\\s*\\.", ".", text, perl = TRUE)
  text <- gsub("(*UCP)[[:space:]]+", " ", text, perl = TRUE)
  text <- gsub("(*UCP)^[\\s,.;:]+", "", text, perl = TRUE)
  trimws(text)
}
