# What's CMAPLE library?

CMAPLE is a C++ reimplementation of [MAPLE](https://www.nature.com/articles/s41588-023-01368-0) - a novel likelihood-based phylogenetic inference method for pandemic-scale epidemiological genomic data. CMAPLE is highly optimized for performance and scalability with many new features.

CMAPLE library provides a set of APIs, which allow users to integrate CMAPLE into existing phylogenetic inference methods.

# How to use?
In the following, we give an instruction of how to include CMAPLE library into a project using CMake build system. Here, we'll take [IQ-TREE](https://github.com/iqtree/iqtree3) as an example.

## Include CMAPLE as a submodule of your project

In your project directory, run
    	
    	git submodule add https://github.com/iqtree/cmaple.git
    	
   
## Update CMakeList to include CMAPLE

    	project(iqtree)
    	
    	# Step 1: Add cmaple directory to the build
    	add_subdirectory(cmaple)
    	# add the main and other directories of your project
    	add_subdirectory(main)
    	
    	# Step 2: Build two executables for DNA and protein data
    	# build an executable for DNA data
    	add_executable(iqtree3
			main.cpp main.h
		)
		# build another executable for protein data
    	add_executable(iqtree3-aa
			main.cpp main.h
		)
		
    	# Step 3: Add the binary tree to the search path for include files so that we can find cmaple/cmaple_config.h
    	include_directories("${PROJECT_BINARY_DIR}/cmaple")
    	
    	# Step 4: Add linking libraries
    	target_link_libraries(iqtree3 main maple)
    	target_link_libraries(iqtree3-aa main maple-aa)

## An example of APIs usage

    	#include “cmaple.h”
    	
    	// Read an alignment from a FASTA file
    	cmaple::Alignment aln("alignment.fasta");
    	
    	// Check if the [C]Maple algorithm is effective to analyse the input alignment
    	if (cmaple::isEffective(aln))
    	{
    		// Initialise a substitution model as GTR
    		cmaple::Model model(cmaple::ModelBase::GTR);
    	
    		// Declare a tree, attaching it to the alignment and model 
			cmaple::Tree tree(&aln, &model);
    	
    		// Infer a maximum likelihood tree
    		tree.infer();
    	
    		// Compute aLRT-SH branch supports of the inferred tree
			tree.computeBranchSupport();
    	
    		// Compute the likelihood of the tree
    		cout << "Log-likelihood: " << tree.computeLh() << endl;
    	
    		// Export the tree in NEWICK format
    		cout << "Tree: " << tree.exportNewick() << endl;
    	}
    	else
    	{
    		// Execute existing methods (e.g., IQ-TREE, RAXML, PHYML) to analyse this alignment
    	}


## Order of less-informative sequences in the exported tree

A sequence that is identical to, or less informative than, a sequence `S` already in the tree is not placed as a node of its own. In the exported tree, it is written as a zero-length tip next to `S`: a polytomy `(S:0,a:0,b:0)` in a multifurcating tree (`MUL_TREE`), a ladder `((S:0,a:0):0,b:0)` in a bifurcating tree (`BIN_TREE`). `S` is always written first. By default, the other tips (`a` and `b` above) are written in a pseudo-random order.
<br> - Tips identical to `S` come first, then the less informative ones. Within each of these two blocks, the order depends only on the seed number and the sequence names. With the same seed number, all exports of a tree (`exportNewick()`, `exportNexus()`) show the same order, regardless of the number of threads. Exporting never changes the tree, so within one run the tree, its likelihood and the branch supports do not depend on this order.
<br> - By default, the seed number is taken from the clock. To make the order reproducible, set it with `cmaple::ParamsBuilder().withRandomSeed(<seed>).build()` and pass the result to the constructor of `cmaple::Tree`.
<br> - To write those tips in the order in which they were added to the tree (as earlier versions did), use `cmaple::ParamsBuilder().withShuffleLessInfoSeqs(false).build()`.

## Tips for Debugging
CMAPLE outputs debugging messages to the standard output `std::cout`. One could control the amount of those messages via setting `cmaple::verbose_mode` to one of the following values.
<br> - `VB_QUIET`: no messages except errors.
<br> - `VB_MED` (default): common messages (showing the processing progress).
<br> - `VB_DEBUG`: as many messages as possible (useful for debugging).


<br>
# More APIs?
CMAPLE APIs are exposed in the following.
<br>[**CMaple**](group__cmaple.html)
<br>[**Alignment**](classcmaple_1_1_alignment.html)
<br>[**Model**](classcmaple_1_1_model.html)
<br>[**Tree**](classcmaple_1_1_tree.html)


<br>
# How to cite CMAPLE?

- CMAPLE 2: to be updated...
- CMAPLE: Nhan Ly-Trong, Chris Bielow, Nicola De Maio, Bui Quang Minh (2024), CMAPLE: Efficient phylogenetic inference in the pandemic era. Mol. Biol. Evol., 41:msae134. <https://doi.org/10.1093/molbev/msae134>


