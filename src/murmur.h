/*
 * MurmurHash3's 32-bit arithmetic (x86, 32-bit; public domain, Austin
 * Appleby): the finalizer, with which the subsampling specification ranks
 * the cells (src/subsample.c), and the mixing of one word, with which a
 * session's digests are made (src/cell_digest.c).
 */

#ifndef CELLUCID_MURMUR_H
#define CELLUCID_MURMUR_H

#include <stdint.h>

static inline uint32_t fmix32(uint32_t h) {
  h ^= h >> 16;
  h *= 0x85ebca6bu;
  h ^= h >> 13;
  h *= 0xc2b2ae35u;
  h ^= h >> 16;
  return h;
}

static inline uint32_t murmur_scramble(uint32_t word) {
  word *= 0xcc9e2d51u;
  word = (word << 15) | (word >> 17);
  return word * 0x1b873593u;
}

static inline uint32_t murmur_step(uint32_t h, uint32_t scrambled) {
  h ^= scrambled;
  h = (h << 13) | (h >> 19);
  return h * 5u + 0xe6546b64u;
}

#endif
