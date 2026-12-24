/*
 * The digests that tell whether an object's cells, and what they carry, are
 * those a session was saved on, bit for bit the web app's
 * (data/cell-order-digest.js, data/field-digest.js) and cellucid-python's:
 * MurmurHash3 of four words a cell -- its original position and up to three
 * more, the zero word for one it does not have -- under two seeds, each of
 * the two hashes summed over the cells modulo 2^32, then finished with the
 * number of cells.
 */

#include <R.h>
#include <Rinternals.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "murmur.h"

/* A value's float32 bit pattern, every NaN (and R's NA) the one NaN. */
static uint32_t float32_word(double value) {
  if (ISNAN(value)) return 0x7fc00000u;
  float rounded = (float)value;
  uint32_t word;
  memcpy(&word, &rounded, sizeof word);
  return word;
}

/*
 * The 32-bit hash of each text of `names` (UTF-8): MurmurHash3 of its bytes
 * under seed 0, its 4-byte blocks read little-endian, a tail of 1 to 3
 * bytes, the byte length mixed in before the final mix.
 */
SEXP cellucid_name_hashes(SEXP names) {
  R_xlen_t n = XLENGTH(names);
  SEXP out = PROTECT(allocVector(REALSXP, n));
  double *hashes = REAL(out);
  for (R_xlen_t i = 0; i < n; i++) {
    SEXP name = STRING_ELT(names, i);
    const unsigned char *bytes = (const unsigned char *)CHAR(name);
    uint32_t length = (uint32_t)LENGTH(name);
    uint32_t whole = length & ~3u;
    uint32_t h = 0;
    for (uint32_t at = 0; at < whole; at += 4) {
      uint32_t block = (uint32_t)bytes[at] | (uint32_t)bytes[at + 1] << 8 | (uint32_t)bytes[at + 2] << 16 |
                       (uint32_t)bytes[at + 3] << 24;
      h = murmur_step(h, murmur_scramble(block));
    }
    uint32_t tail = 0;
    for (uint32_t at = whole; at < length; at++) tail |= (uint32_t)bytes[at] << (8 * (at - whole));
    hashes[i] = fmix32(h ^ murmur_scramble(tail) ^ length);
  }
  UNPROTECT(1);
  return out;
}

/*
 * The digest of some cells, as 16 lowercase hex digits. `words` is a matrix
 * of doubles, a row a cell, of 1 to 3 columns: values to round to float32
 * (`values`), or 32-bit words as they are. `positions`: each cell's original
 * position, NULL where row i is position i.
 */
SEXP cellucid_cell_digest(SEXP words, SEXP positions, SEXP values) {
  R_xlen_t cells = Rf_nrows(words);
  int width = Rf_ncols(words);
  if (TYPEOF(words) != REALSXP || width < 1 || width > 3) {
    Rf_error("A digest is taken over 1 to 3 columns of doubles.");
  }
  int numbered = !Rf_isNull(positions);
  if (numbered && (TYPEOF(positions) != REALSXP || XLENGTH(positions) != cells)) {
    Rf_error("A digest names one original position per cell.");
  }
  int as_float32 = Rf_asLogical(values) == TRUE;
  const double *x = REAL(words);
  const double *at = numbered ? REAL(positions) : NULL;
  uint32_t low = 0, high = 0;
  for (R_xlen_t i = 0; i < cells; i++) {
    uint32_t position = murmur_scramble((uint32_t)(uint64_t)(numbered ? at[i] : (double)i));
    uint32_t a = murmur_step(0x9e3779b1u, position);
    uint32_t b = murmur_step(0x85ebca6bu, position);
    for (int column = 0; column < 3; column++) {
      uint32_t word = 0;
      if (column < width) {
        double value = x[i + cells * column];
        word = murmur_scramble(as_float32 ? float32_word(value) : (uint32_t)value);
      }
      a = murmur_step(a, word);
      b = murmur_step(b, word);
    }
    /* The length of what was hashed: four words, 16 bytes. */
    low += fmix32(a ^ 16u);
    high += fmix32(b ^ 16u);
  }
  uint32_t count = (uint32_t)cells;
  char text[17];
  snprintf(text, sizeof text, "%08x%08x", (unsigned int)fmix32(high ^ fmix32(count ^ 0x297a2d39u)),
           (unsigned int)fmix32(low ^ fmix32(count ^ 0x2c1b3c6du)));
  return mkString(text);
}
