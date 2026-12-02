#include "gtest/gtest.h"
#include "../maple/cmaple.h"
#include "../utils/lessinfoorder.h"
#include <map>
#include <set>
#include <sstream>

using namespace cmaple;

namespace {
// a group: a leaf followed by its less-info-seqs, in the order in which they
// are written; the groups of a tree are stored by the name of their leaf
typedef std::map<std::string, std::vector<std::string>> Groups;
const std::string CLADE_SUFFIX = "_MinorSeqsClade";

// Remove the annotations "[...]" from a tree string
std::string removeAnnotations(const std::string& text)
{
    std::string output;
    bool in_annotation = false;
    for (const char ch : text)
    {
        if (ch == '[' || ch == ']')
            in_annotation = (ch == '[');
        else if (!in_annotation)
            output += ch;
    }
    return output;
}

// Split a string at the given delimiters (empty items are skipped)
std::vector<std::string> split(const std::string& text, const std::string& delimiters)
{
    std::vector<std::string> items;
    std::string::size_type start = 0;
    while (start < text.length())
    {
        std::string::size_type end = text.find_first_of(delimiters, start);
        if (end == std::string::npos)
            end = text.length();
        if (end > start)
            items.push_back(text.substr(start, end - start));
        start = end + 1;
    }
    return items;
}

// The tree string of a tree in NEXUS format
std::string treeOfNexus(const std::string& nexus)
{
    const std::string tree_tag = "[&R] ";
    return nexus.substr(nexus.find(tree_tag) + tree_tag.length());
}

// The nodes ("name:length") of a tree string, sorted: two trees that differ
// only in the order of their nodes give the same list
std::vector<std::string> sortedNodes(const std::string& tree_str)
{
    std::vector<std::string> tree_nodes = split(removeAnnotations(tree_str), "(),;");
    std::sort(tree_nodes.begin(), tree_nodes.end());
    return tree_nodes;
}

// The names of the leaves of a tree string, in the order in which they are written
std::vector<std::string> leafNames(const std::string& tree_str)
{
    const std::string newick = removeAnnotations(tree_str);
    std::vector<std::string> names;
    for (std::string::size_type i = 0; i + 1 < newick.length(); ++i)
        if ((newick[i] == '(' || newick[i] == ',') && newick[i + 1] != '(')
            names.push_back(newick.substr(i + 1, newick.find(':', i) - i - 1));
    return names;
}

// Extract the groups "(leaf:0,seq1:0,seq2:0)leaf_MinorSeqsClade" from a
// multifurcating tree string with internal names
Groups groupsOfTree(const std::string& tree_str)
{
    const std::string newick = removeAnnotations(tree_str);
    Groups groups;
    std::string::size_type pos = newick.find(CLADE_SUFFIX);
    for (; pos != std::string::npos; pos = newick.find(CLADE_SUFFIX, pos + 1))
    {
        const std::string::size_type close = newick.rfind(')', pos);
        const std::string::size_type open = newick.rfind('(', close);
        std::vector<std::string> names = split(newick.substr(open + 1, close - open - 1), ",");
        for (std::string& name : names)
            name = name.substr(0, name.rfind(':'));
        groups[newick.substr(close + 1, pos - close - 1)] = names;
    }
    return groups;
}

// Tells whether two sequences are identical, by the test that CMAPLE uses
// when it reads a tree with --sprta --sprta-zero-branch
// (SeqRegions::compareWithSample() with check_ident_only = TRUE)
class IdentityTest
{
public:
    explicit IdentityTest(Alignment& aln) : aln_(aln)
    {
        for (size_t i = 0; i < aln.data.size(); ++i)
            index_of_[aln.data[i].seq_name] = i;
    }

    bool identical(const std::string& name_1, const std::string& name_2) const
    {
        const std::unique_ptr<SeqRegions> regions_1 = regions(name_1);
        const std::unique_ptr<SeqRegions> regions_2 = regions(name_2);
        return regions_1->compareWithSample(*regions_2,
            static_cast<PositionType>(aln_.ref_seq.size()), &aln_, true) == 1;
    }

private:
    std::unique_ptr<SeqRegions> regions(const std::string& name) const
    {
        return aln_.data[index_of_.at(name)].getLowerLhVector(
            aln_.ref_seq, aln_.num_states, aln_.getSeqType());
    }

    Alignment& aln_;
    std::map<std::string, size_t> index_of_;
};

// A group in the plain order of a seed number (all sequences after the leaf
// in one block)
std::vector<std::string> keyOrderedGroup(const std::vector<std::string>& group, const uint64_t seed)
{
    std::vector<uint32_t> seqs, ordered_seqs;
    for (uint32_t i = 1; i < group.size(); ++i)
        seqs.push_back(i);
    orderLessInfoSeqsForOutput(seqs, group, seed, ordered_seqs);
    std::vector<std::string> expected_group{group[0]};
    for (const uint32_t seq : ordered_seqs)
        expected_group.push_back(group[seq]);
    return expected_group;
}

// The order in which a group must be written for a seed number: the leaf,
// then the sequences identical to it, then the others, each block in the
// order of the seed number
std::vector<std::string> expectedGroup(const std::vector<std::string>& group, const uint64_t seed,
                                       const IdentityTest& identity)
{
    std::vector<uint32_t> identical_seqs, other_seqs, ordered_seqs;
    for (uint32_t i = 1; i < group.size(); ++i)
        (identity.identical(group[0], group[i]) ? identical_seqs : other_seqs).push_back(i);
    std::vector<std::string> expected_group{group[0]};
    for (const std::vector<uint32_t>* block : {&identical_seqs, &other_seqs})
    {
        orderLessInfoSeqsForOutput(*block, group, seed, ordered_seqs);
        for (const uint32_t seq : ordered_seqs)
            expected_group.push_back(group[seq]);
    }
    return expected_group;
}

// The groups of a tree as sets of names (whichever sequence is the leaf)
std::set<std::set<std::string>> groupSets(const Groups& groups)
{
    std::set<std::set<std::string>> group_sets;
    for (const auto& group : groups)
        group_sets.emplace(group.second.begin(), group.second.end());
    return group_sets;
}

// Check that, in a tree read back, the leaf of every group of the original
// tree and all sequences identical to it are in one group again
void checkIdenticalMerged(const Groups& groups, const std::set<std::set<std::string>>& read_back,
                          const IdentityTest& identity, const std::string& label)
{
    std::map<std::string, const std::set<std::string>*> group_of;
    for (const std::set<std::string>& group : read_back)
        for (const std::string& name : group)
            group_of[name] = &group;
    size_t num_identical = 0;
    for (const auto& group : groups)
    {
        const std::string& leaf = group.second[0];
        for (size_t i = 1; i < group.second.size(); ++i)
        {
            if (!identity.identical(leaf, group.second[i]))
                continue;
            ++num_identical;
            EXPECT_TRUE(group_of.count(leaf) && group_of.count(group.second[i])
                        && group_of.at(leaf) == group_of.at(group.second[i]))
                << label << ": " << group.second[i] << " is not merged with " << leaf;
        }
    }
    EXPECT_GT(num_identical, 0u) << label;
}

// Check a tree in NEXUS format: the tree has the given groups, and the
// taxlabels list every group in the same order as the tree
void checkNexus(const std::string& nexus, const Groups& groups)
{
    const std::string taxa_tag = "\ttaxlabels\n";
    const std::string::size_type taxa_start = nexus.find(taxa_tag) + taxa_tag.length();
    const std::vector<std::string> labels =
        split(nexus.substr(taxa_start, nexus.find(";\nend;", taxa_start) - taxa_start), "\t\n");
    EXPECT_EQ(groupsOfTree(treeOfNexus(nexus)), groups);
    for (const auto& group : groups)
    {
        const auto first = std::find(labels.begin(), labels.end(), group.first);
        ASSERT_LE(group.second.size(), static_cast<size_t>(labels.end() - first));
        EXPECT_TRUE(std::equal(group.second.begin(), group.second.end(), first))
            << "taxlabels of " << group.first;
    }
}

// The path to the example directory (the tests run in <build>/unittest)
std::string exampleDir()
{
    return fileExists("../../example/example.maple") ? "../../example/" : "../example/";
}
}  // namespace

/*
    exportString() with an order of less-info-seqs given by the caller
 */
TEST(LessInfoExport, TestExportStringWithOrder)
{
    std::vector<std::string> seq_names;
    for (int i = 0; i < 10; ++i)
        seq_names.emplace_back("sequence " + convertIntToString(i));
    PhyloNode node(LeafNode(1));
    node.addLessInfoSeqs(3);
    node.addLessInfoSeqs(6);
    node.addLessInfoSeqs(8);
    node.setUpperLength(0.5);

    // the leaf itself stays first; the clade is still named after it
    const std::vector<NumSeqsType> order{8, 3, 6};
    EXPECT_EQ(node.exportString(true, seq_names, false, false, false, "", &order),
        "(((sequence 1:0,sequence 8:0):0,sequence 3:0):0,sequence 6:0):0.5");
    EXPECT_EQ(node.exportString(false, seq_names, true, false, false, "", &order),
        "(sequence 1:0,sequence 8:0,sequence 3:0,sequence 6:0)sequence 1_MinorSeqsClade:0.5");

    // the stored list is unchanged; without an order, it is written as stored
    EXPECT_EQ(node.getLessInfoSeqs(), (std::vector<NumSeqsType>{3, 6, 8}));
    EXPECT_EQ(node.exportString(false, seq_names, false, false, false, ""),
        "(sequence 1:0,sequence 3:0,sequence 6:0,sequence 8:0):0.5");
}

/*
    The order of less-info-seqs in the NEWICK and NEXUS strings of a tree
 */
TEST(LessInfoExport, TestExportTree)
{
    Alignment aln(exampleDir() + "test_5K.maple");
    Model model(cmaple::ModelBase::GTR);
    Tree tree(&aln, &model, "", false, ParamsBuilder().withRandomSeed(1).build());
    std::ostream null_stream(nullptr);
    tree.infer(1, Tree::FAST_TREE_SEARCH, false, false, null_stream);
    const IdentityTest identity(aln);

    // the stored order (as in earlier versions)
    tree.params->shuffle_less_info_seqs = false;
    const std::string mul_stored = tree.exportNewick(Tree::MUL_TREE, true);
    const std::string bin_stored = tree.exportNewick(Tree::BIN_TREE);
    const Groups groups_stored = groupsOfTree(mul_stored);

    // the pseudo-random order of the seed number 1 (the default behaviour)
    tree.params->shuffle_less_info_seqs = true;
    const std::string mul_seed_1 = tree.exportNewick(Tree::MUL_TREE, true);
    const std::string bin_seed_1 = tree.exportNewick(Tree::BIN_TREE);
    const Groups groups_seed_1 = groupsOfTree(mul_seed_1);

    // every group starts with its leaf, followed by the same sequences in the
    // order of the seed number, those identical to the leaf first; nothing
    // else changes
    size_t num_reordered_groups = 0;
    ASSERT_EQ(groups_seed_1.size(), groups_stored.size());
    for (const auto& group : groups_stored)
    {
        EXPECT_EQ(group.second[0], group.first);
        EXPECT_EQ(groups_seed_1.at(group.first), expectedGroup(group.second, 1, identity));
        num_reordered_groups += groups_seed_1.at(group.first) != group.second;
    }
    EXPECT_GT(num_reordered_groups, 0u);
    EXPECT_EQ(sortedNodes(mul_seed_1), sortedNodes(mul_stored));
    EXPECT_EQ(sortedNodes(bin_seed_1), sortedNodes(bin_stored));

    // all exports show the same order: the binary tree, the tree and the
    // taxlabels in NEXUS format, and repeated calls
    EXPECT_EQ(leafNames(bin_seed_1), leafNames(mul_seed_1));
    checkNexus(tree.exportNexus(Tree::MUL_TREE), groups_seed_1);
    EXPECT_EQ(leafNames(treeOfNexus(tree.exportNexus(Tree::BIN_TREE))), leafNames(mul_seed_1));
    EXPECT_EQ(tree.exportNewick(Tree::MUL_TREE, true), mul_seed_1);

    // another seed number -> another order of the same tree
    tree.params->ran_seed = 2;
    const std::string mul_seed_2 = tree.exportNewick(Tree::MUL_TREE, true);
    EXPECT_NE(mul_seed_2, mul_seed_1);
    for (const auto& group : groupsOfTree(mul_seed_2))
        EXPECT_EQ(group.second, expectedGroup(groups_stored.at(group.first), 2, identity));
    tree.params->ran_seed = 1;
    EXPECT_EQ(tree.exportNewick(Tree::MUL_TREE, true), mul_seed_1);

    // exporting did not change the lists stored in the tree
    tree.params->shuffle_less_info_seqs = false;
    EXPECT_EQ(tree.exportNewick(Tree::MUL_TREE, true), mul_stored);
    EXPECT_EQ(tree.exportNewick(Tree::BIN_TREE), bin_stored);
}

/*
    The rows of the TSV file follow the same order as the tree
 */
TEST(LessInfoExport, TestExportTsv)
{
    Alignment aln(exampleDir() + "test_100.maple");
    Model model(cmaple::ModelBase::GTR);
    Tree tree(&aln, &model, "", false, ParamsBuilder().withRandomSeed(1)
        .withComputeSPRTA(true).withOutAlterSPR(true).build());
    std::ostream null_stream(nullptr);
    tree.infer(1, Tree::NORMAL_TREE_SEARCH, false, true, null_stream);

    // the groups in the tree and in the taxlabels (NEXUS format)
    const IdentityTest identity(aln);
    const std::string nexus = tree.exportNexus(Tree::MUL_TREE);
    const Groups groups = groupsOfTree(treeOfNexus(nexus));
    checkNexus(nexus, groups);
    size_t num_multi_seq_groups = 0;
    for (const auto& group : groups)
    {
        EXPECT_EQ(group.second, expectedGroup(group.second, 1, identity));
        num_multi_seq_groups += group.second.size() > 2;
    }
    // only a group with two or more less-info-seqs can be reordered: make
    // sure that this test sees such groups
    EXPECT_GT(num_multi_seq_groups, 0u);

    // the groups in the TSV file: the rows that are collapsed to the same clade
    Groups tsv_groups;
    for (const std::string& row : split(tree.exportTSV(), "\n"))
    {
        const std::string::size_type tab_1 = row.find('\t');
        const std::string::size_type tab_2 = row.find('\t', tab_1 + 1);
        const std::string clade = row.substr(tab_1 + 1, tab_2 - tab_1 - 1);
        const std::string::size_type suffix_pos = clade.rfind(CLADE_SUFFIX);
        if (suffix_pos != std::string::npos
            && suffix_pos + CLADE_SUFFIX.length() == clade.length())
            tsv_groups[clade.substr(0, suffix_pos)].push_back(row.substr(0, tab_1));
    }
    EXPECT_EQ(tsv_groups, groups);
}

/*
    The default of the flag, and ParamsBuilder::withShuffleLessInfoSeqs()
 */
TEST(LessInfoExport, TestParamsBuilder)
{
    // the flag is TRUE by default
    EXPECT_TRUE(ParamsBuilder().build()->shuffle_less_info_seqs);
    EXPECT_FALSE(ParamsBuilder().withShuffleLessInfoSeqs(false).build()
        ->shuffle_less_info_seqs);
    EXPECT_TRUE(ParamsBuilder().withShuffleLessInfoSeqs(false)
        .withShuffleLessInfoSeqs(true).build()->shuffle_less_info_seqs);

    // infer the same tree twice: with and without the flag
    Alignment aln_1(exampleDir() + "test_100.maple");
    Alignment aln_2(exampleDir() + "test_100.maple");
    Model model_1(cmaple::ModelBase::GTR);
    Model model_2(cmaple::ModelBase::GTR);
    Tree tree_stored(&aln_1, &model_1, "", false, ParamsBuilder()
        .withRandomSeed(1).withShuffleLessInfoSeqs(false).build());
    Tree tree_shuffled(&aln_2, &model_2, "", false, ParamsBuilder()
        .withRandomSeed(1).build());
    std::ostream null_stream(nullptr);
    tree_stored.infer(1, Tree::FAST_TREE_SEARCH, false, false, null_stream);
    tree_shuffled.infer(1, Tree::FAST_TREE_SEARCH, false, false, null_stream);

    // the tree built with withShuffleLessInfoSeqs(false) writes the stored
    // order; the other tree writes the order of the seed number
    const std::string stored = tree_stored.exportNewick(Tree::MUL_TREE, true);
    const std::string shuffled = tree_shuffled.exportNewick(Tree::MUL_TREE, true);
    EXPECT_NE(shuffled, stored);
    const Groups groups_shuffled = groupsOfTree(shuffled);
    const IdentityTest identity(aln_2);
    for (const auto& group : groupsOfTree(stored))
        EXPECT_EQ(groups_shuffled.at(group.first), expectedGroup(group.second, 1, identity));

    // the two trees differ in nothing else
    tree_shuffled.params->shuffle_less_info_seqs = false;
    EXPECT_EQ(tree_shuffled.exportNewick(Tree::MUL_TREE, true), stored);
}

/*
    The sequences identical to a leaf are written before the other ones, so
    that a tree read with --sprta --sprta-zero-branch (which merges only
    identical sequences, and stops at the first tip of a zero-length ladder
    that is not identical) merges as many sequences as a tree written in the
    stored order
 */
TEST(LessInfoExport, TestIdenticalFirst)
{
    Alignment aln(exampleDir() + "test_5K.maple");
    Model model(cmaple::ModelBase::GTR);
    Tree tree(&aln, &model, "", false, ParamsBuilder().withRandomSeed(1).build());
    std::ostream null_stream(nullptr);
    tree.infer(1, Tree::FAST_TREE_SEARCH, false, false, null_stream);
    const IdentityTest identity(aln);

    // the groups of the tree (the members as stored)
    tree.params->shuffle_less_info_seqs = false;
    const Groups groups_stored = groupsOfTree(tree.exportNewick(Tree::MUL_TREE, true));
    tree.params->shuffle_less_info_seqs = true;

    // read a tree again, as with -t ... --sprta --sprta-zero-branch (without
    // the messages of the reader)
    const auto readBack = [](const std::string& tree_str) {
        const VerboseMode verbose = cmaple::verbose_mode;
        cmaple::verbose_mode = VB_QUIET;
        Alignment aln_in(exampleDir() + "test_5K.maple");
        Model model_in(cmaple::ModelBase::GTR);
        std::istringstream tree_stream(tree_str);
        Tree tree_in(&aln_in, &model_in, tree_stream, false,
                     ParamsBuilder().withRandomSeed(1).withComputeSPRTA(true)
                         .withComputeSPRTAZeroBranches(true).build());
        cmaple::verbose_mode = verbose;
        return groupSets(groupsOfTree(tree_in.exportNewick(Tree::MUL_TREE, true)));
    };
    std::set<std::set<std::string>> first_read_back;

    for (const uint64_t seed : {1, 2, 3})
    {
        tree.params->ran_seed = seed;
        const std::string mul_tree = tree.exportNewick(Tree::MUL_TREE, true);

        // in every group, no sequence identical to the leaf comes after one
        // that is not; count the groups that hold both kinds, and those in
        // which this order differs from the plain order of the seed number
        size_t num_mixed_groups = 0;
        size_t num_not_key_ordered_groups = 0;
        for (const auto& group : groupsOfTree(mul_tree))
        {
            bool seen_identical = false;
            bool seen_other = false;
            for (size_t i = 1; i < group.second.size(); ++i)
            {
                if (identity.identical(group.second[0], group.second[i]))
                {
                    EXPECT_FALSE(seen_other) << group.second[i] << " in the group of " << group.first;
                    seen_identical = true;
                }
                else
                    seen_other = true;
            }
            num_mixed_groups += seen_identical && seen_other;
            num_not_key_ordered_groups += group.second != keyOrderedGroup(group.second, seed);
        }
        EXPECT_GT(num_mixed_groups, 0u) << "seed " << seed;
        EXPECT_GT(num_not_key_ordered_groups, 0u) << "seed " << seed;

        // read back, the binary and the multifurcating tree merge every
        // sequence identical to a leaf, and all give the same groups
        const std::set<std::set<std::string>> bin_read_back = readBack(tree.exportNewick(Tree::BIN_TREE));
        const std::set<std::set<std::string>> mul_read_back = readBack(tree.exportNewick(Tree::MUL_TREE));
        checkIdenticalMerged(groups_stored, bin_read_back, identity, "binary, seed " + std::to_string(seed));
        checkIdenticalMerged(groups_stored, mul_read_back, identity, "multifurcating, seed " + std::to_string(seed));
        if (first_read_back.empty())
            first_read_back = bin_read_back;
        EXPECT_EQ(bin_read_back, first_read_back) << "seed " << seed;
        EXPECT_EQ(mul_read_back, first_read_back) << "seed " << seed;
    }
}

/*
    After the alignment is read again (which detaches the tree from it), an
    export does not use the alignment any more: every group is written as one
    block in the order of the seed number
 */
TEST(LessInfoExport, TestExportAfterAlnReread)
{
    Alignment aln(exampleDir() + "test_5K.maple");
    Model model(cmaple::ModelBase::GTR);
    Tree tree(&aln, &model, "", false, ParamsBuilder().withRandomSeed(1).build());
    std::ostream null_stream(nullptr);
    tree.infer(1, Tree::FAST_TREE_SEARCH, false, false, null_stream);
    tree.params->shuffle_less_info_seqs = false;
    const Groups groups_stored = groupsOfTree(tree.exportNewick(Tree::MUL_TREE, true));
    tree.params->shuffle_less_info_seqs = true;

    // read a smaller alignment into the same object
    aln.read(exampleDir() + "test_100.maple");
    size_t num_multi_seq_groups = 0;
    for (const auto& group : groupsOfTree(tree.exportNewick(Tree::MUL_TREE, true)))
    {
        EXPECT_EQ(group.second, keyOrderedGroup(groups_stored.at(group.first), 1));
        num_multi_seq_groups += group.second.size() > 2;
    }
    EXPECT_GT(num_multi_seq_groups, 0u);
}
