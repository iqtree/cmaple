#pragma once

#include <algorithm>
#include <cstdint>
#include <string>
#include <vector>

namespace cmaple {
/*! \cond PRIVATE */

/**
 The finalizer of the SplitMix64 generator: a bijection on 64-bit integers in
 which every input bit affects every output bit. It uses only unsigned 64-bit
 arithmetic, so it returns the same value on every platform, compiler and
 standard library.
 */
inline uint64_t mixBits64(uint64_t value) {
  value = (value ^ (value >> 30)) * 0xBF58476D1CE4E5B9ULL;
  value = (value ^ (value >> 27)) * 0x94D049BB133111EBULL;
  return value ^ (value >> 31);
}

/**
 FNV-1a (64-bit) hash of the bytes of a string. Unlike std::hash, it returns
 the same value on every platform, compiler and standard library.
 */
inline uint64_t hashFNV1a64(const std::string& str) {
  uint64_t hash = 0xCBF29CE484222325ULL;
  for (const char character : str) {
    // go through unsigned char: plain char is signed on some platforms and
    // unsigned on others
    hash ^= static_cast<uint64_t>(static_cast<unsigned char>(character));
    hash *= 0x100000001B3ULL;
  }
  return hash;
}

/**
 Turn a seed number into the constant used by lessInfoSeqOrderKey().
 Neighbouring seed numbers (1, 2, 3, ...) give unrelated constants.
 */
inline uint64_t lessInfoSeqOrderStream(const uint64_t seed) {
  return mixBits64(seed + 0x9E3779B97F4A7C15ULL);
}

/**
 The random priority of a sequence when the less-informative sequences of a
 leaf are written to output files. It depends only on the seed number (via
 lessInfoSeqOrderStream()) and on the sequence name.
 */
inline uint64_t lessInfoSeqOrderKey(const uint64_t stream,
                                    const std::string& seq_name) {
  return mixBits64(stream ^ hashFNV1a64(seq_name));
}

/**
 Put the less-informative sequences of a leaf into the random order in which
 they are written to output files: ascending lessInfoSeqOrderKey(). Ties (which
 need a collision of 64-bit hashes) are broken by the sequence name, then by
 the sequence index.

 The result is a pure function of the seed number and of the names of the
 sequences in the list. It does NOT depend on the order of less_info_seqs, on
 earlier calls, on the number of threads, or on the platform, compiler or
 standard library (no std::shuffle, std::hash, random engine or distribution is
 used). Over the seed numbers, the orders of a list are spread approximately
 uniformly: this is the order of a hash, not an exact shuffle. With the default
 seed number (the microseconds of the clock: 10^6 values), at most 10^6
 different orders of a list can occur.

 NOTE: do not change the constants or the formula: the order that a seed
 number reproduces (and the known answers in unittest/lessinfoorder_test.cpp)
 depends on them.

 @param[in] less_info_seqs indices (into seq_names) of the sequences
 @param[in] seq_names names of all sequences
 @param[in] seed the seed number
 @param[out] ordered_seqs the same indices in the output order
 */
template <class SeqIndexType>
void orderLessInfoSeqsForOutput(const std::vector<SeqIndexType>& less_info_seqs,
                                const std::vector<std::string>& seq_names,
                                const uint64_t seed,
                                std::vector<SeqIndexType>& ordered_seqs) {
  struct KeyedSeq {
    uint64_t key;
    SeqIndexType seq;
  };

  // compute the key of each sequence (once)
  const uint64_t stream = lessInfoSeqOrderStream(seed);
  std::vector<KeyedSeq> keyed_seqs;
  keyed_seqs.reserve(less_info_seqs.size());
  for (const SeqIndexType seq : less_info_seqs) {
    keyed_seqs.push_back({lessInfoSeqOrderKey(stream, seq_names[seq]), seq});
  }

  // sort by a strict total order, so that the result is unique: it depends
  // neither on the input order nor on the sorting algorithm
  std::sort(keyed_seqs.begin(), keyed_seqs.end(),
            [&seq_names](const KeyedSeq& seq_1, const KeyedSeq& seq_2) {
              if (seq_1.key != seq_2.key) {
                return seq_1.key < seq_2.key;
              }
              const int name_order =
                  seq_names[seq_1.seq].compare(seq_names[seq_2.seq]);
              if (name_order != 0) {
                return name_order < 0;
              }
              return seq_1.seq < seq_2.seq;
            });

  // extract the ordered indices
  ordered_seqs.clear();
  ordered_seqs.reserve(keyed_seqs.size());
  for (const KeyedSeq& keyed_seq : keyed_seqs) {
    ordered_seqs.push_back(keyed_seq.seq);
  }
}

/*! \endcond */
}  // namespace cmaple
