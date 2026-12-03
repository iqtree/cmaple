#include "gtest/gtest.h"
#include "../utils/lessinfoorder.h"
#include <map>

using namespace cmaple;

namespace {
/*
    Generate the names "sequence 0", "sequence 1", ...
 */
std::vector<std::string> makeSeqNames(const size_t num_seqs)
{
    std::vector<std::string> seq_names;
    seq_names.reserve(num_seqs);
    for (size_t i = 0; i < num_seqs; ++i)
        seq_names.emplace_back("sequence " + std::to_string(i));
    return seq_names;
}

/*
    Shortcut to call orderLessInfoSeqsForOutput()
 */
std::vector<uint32_t> orderSeqs(const std::vector<uint32_t>& seqs,
    const std::vector<std::string>& seq_names, const uint64_t seed)
{
    std::vector<uint32_t> ordered_seqs;
    orderLessInfoSeqsForOutput(seqs, seq_names, seed, ordered_seqs);
    return ordered_seqs;
}
}  // namespace

/*
    Known answers of the building blocks.
    They must be the same on all platforms, compilers and standard libraries
 */
TEST(LessInfoOrder, TestKnownAnswersOfHashes)
{
    // mixBits64(): the finalizer of SplitMix64
    EXPECT_EQ(mixBits64(0), 0ULL);
    // the first output of SplitMix64 seeded with 0
    EXPECT_EQ(mixBits64(0x9E3779B97F4A7C15ULL), 0xE220A8397B1DCDAFULL);

    // hashFNV1a64(): the published test vectors of FNV-1a (64-bit)
    EXPECT_EQ(hashFNV1a64(""), 0xCBF29CE484222325ULL);
    EXPECT_EQ(hashFNV1a64("a"), 0xAF63DC4C8601EC8CULL);
    EXPECT_EQ(hashFNV1a64("foobar"), 0x85944171F73967E8ULL);
    // bytes >= 0x80 must be read as unsigned on all platforms
    EXPECT_EQ(hashFNV1a64("\xC3\xA9"), 0x0AC21707B7181E01ULL);

    // the key of a sequence
    EXPECT_EQ(lessInfoSeqOrderStream(1), 0x910A2DEC89025CC1ULL);
    EXPECT_EQ(lessInfoSeqOrderKey(lessInfoSeqOrderStream(1), "sequence 3"),
              0xD0951D6C9CE4A650ULL);
}

/*
    Known orders: the same seed number must give the same order
    on all platforms, compilers and standard libraries
 */
TEST(LessInfoOrder, TestKnownOrders)
{
    const std::vector<std::string> seq_names = makeSeqNames(10);
    const std::vector<uint32_t> seqs{3, 6, 8, 2, 9, 0, 4};

    EXPECT_EQ(orderSeqs(seqs, seq_names, 0),
              (std::vector<uint32_t>{2, 4, 0, 9, 8, 3, 6}));
    EXPECT_EQ(orderSeqs(seqs, seq_names, 1),
              (std::vector<uint32_t>{8, 4, 9, 2, 0, 6, 3}));
    EXPECT_EQ(orderSeqs(seqs, seq_names, 42),
              (std::vector<uint32_t>{2, 6, 0, 3, 4, 8, 9}));
    EXPECT_EQ(orderSeqs(seqs, seq_names, 386899),
              (std::vector<uint32_t>{0, 6, 3, 8, 9, 2, 4}));
    EXPECT_EQ(orderSeqs(seqs, seq_names, 18446744073709551615ULL),
              (std::vector<uint32_t>{4, 3, 6, 2, 9, 0, 8}));

    // the input is unchanged
    EXPECT_EQ(seqs, (std::vector<uint32_t>{3, 6, 8, 2, 9, 0, 4}));
}

/*
    The order must not depend on the stored (insertion) order, which varies
    with thread timing when sequences are placed with several threads
 */
TEST(LessInfoOrder, TestIndependentOfInputOrder)
{
    const std::vector<std::string> seq_names = makeSeqNames(10);
    std::vector<uint32_t> seqs{0, 2, 3, 4, 6, 8, 9};
    const std::vector<uint32_t> expected_order{8, 4, 9, 2, 0, 6, 3};

    // try all 5040 input orders
    size_t num_input_orders = 0;
    do
    {
        EXPECT_EQ(orderSeqs(seqs, seq_names, 1), expected_order);
        ++num_input_orders;
    } while (std::next_permutation(seqs.begin(), seqs.end()));
    EXPECT_EQ(num_input_orders, 5040u);

    // the relative order of two sequences does not depend on
    // which other sequences are in the list
    EXPECT_EQ(orderSeqs({3, 8}, seq_names, 1), (std::vector<uint32_t>{8, 3}));
    EXPECT_EQ(orderSeqs({6, 4, 2}, seq_names, 1),
              (std::vector<uint32_t>{4, 2, 6}));
}

/*
    Empty lists, single sequences, and identical names
 */
TEST(LessInfoOrder, TestEdgeCases)
{
    std::vector<std::string> seq_names = makeSeqNames(10);

    // empty list
    EXPECT_TRUE(orderSeqs({}, seq_names, 1).empty());

    // one sequence
    EXPECT_EQ(orderSeqs({7}, seq_names, 1), (std::vector<uint32_t>{7}));

    // the output buffer is overwritten, not appended to
    std::vector<uint32_t> ordered_seqs{1, 2, 3, 4, 5};
    orderLessInfoSeqsForOutput(std::vector<uint32_t>{7}, seq_names, 1,
                               ordered_seqs);
    EXPECT_EQ(ordered_seqs, (std::vector<uint32_t>{7}));

    // identical names (identical keys) -> ordered by the sequence index
    seq_names[5] = seq_names[2];
    seq_names[7] = seq_names[2];
    EXPECT_EQ(orderSeqs({7, 2, 5}, seq_names, 1),
              (std::vector<uint32_t>{2, 5, 7}));
    EXPECT_EQ(orderSeqs({5, 7, 2}, seq_names, 99),
              (std::vector<uint32_t>{2, 5, 7}));
}

/*
    Over the seed numbers, every order must be (about) equally frequent,
    also for consecutive seed numbers 0, 1, 2, ...
    This test is deterministic: it always computes the same statistic
 */
TEST(LessInfoOrder, TestUniformOverSeeds)
{
    const std::vector<std::string> seq_names = makeSeqNames(10);
    const std::vector<uint32_t> seqs{3, 6, 8, 2};
    const uint64_t num_seeds = 240000;

    // count how often each of the 24 orders occurs
    std::map<std::vector<uint32_t>, uint64_t> order_counts;
    for (uint64_t seed = 0; seed < num_seeds; ++seed)
        ++order_counts[orderSeqs(seqs, seq_names, seed)];
    EXPECT_EQ(order_counts.size(), 24u);

    // chi-square test with 23 degrees of freedom
    const double expected_count = static_cast<double>(num_seeds) / 24;
    double chi_square = 0;
    for (const auto& order_count : order_counts)
    {
        const double diff =
            static_cast<double>(order_count.second) - expected_count;
        chi_square += diff * diff / expected_count;
    }
    // 49.73 is the 99.9% quantile; the actual value is about 22.14
    EXPECT_LT(chi_square, 49.73);
}
