enable_testing()

file(COPY "${PROJECT_SOURCE_DIR}/example" DESTINATION "${PROJECT_BINARY_DIR}")

add_executable(
  cmaple_maintest EXCLUDE_FROM_ALL         ## todo: should be called 'SeqRegions_test'
  cmaple_test.cpp
  phylonode_test.cpp
  seqregions_test.cpp
  model_test.cpp
  alignment_test.cpp
  matrix_test.cpp
  ratevariation_test.cpp
  sequence_test.cpp
  seqregion_test.cpp
  mutation_test.cpp
)
target_link_libraries(
  cmaple_maintest
  GTest::gtest_main    ## contains the main() function. No need to write one yourself
  cmaple_utils
  ncl nclextra
  cmaple_model
  cmaple_alignment
  cmaple_tree
  maple
)

include(GoogleTest)
gtest_discover_tests(cmaple_maintest)

## Tests of the output order of less-informative sequences (the sequences that
## are written as zero-length tips next to an identical or more informative
## sequence). They are kept in targets of their own, so that they can be built
## and run independently of cmaple_maintest (run them from <build>/unittest):
##   cmake --build <build> --target cmaple_lessinfoorder_test cmaple_lessinfo_export_test
## 1. the order function alone (header-only: it needs no CMAPLE library)
add_executable(
  cmaple_lessinfoorder_test EXCLUDE_FROM_ALL
  lessinfoorder_test.cpp
)
target_link_libraries(
  cmaple_lessinfoorder_test
  GTest::gtest_main
)
gtest_discover_tests(cmaple_lessinfoorder_test)

## 2. the order in the strings exported from a tree (NEWICK, NEXUS, TSV)
add_executable(
  cmaple_lessinfo_export_test EXCLUDE_FROM_ALL
  lessinfo_export_test.cpp
)
target_link_libraries(
  cmaple_lessinfo_export_test
  GTest::gtest_main
  cmaple_utils
  ncl nclextra
  cmaple_model
  cmaple_alignment
  cmaple_tree
  maple
)
gtest_discover_tests(cmaple_lessinfo_export_test)
