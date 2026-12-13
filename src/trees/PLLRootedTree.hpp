#pragma once

#include <memory>

#include <util/CArrayRange.hpp>
#include <util/types.hpp>

const double DEFAULT_SPECIES_BL = 1.0;

/**
 *  Data types and functions not provided in coraxlib
 */
typedef struct corax_rnode_s {
  char *label;
  double length;
  unsigned int node_index;
  unsigned int clv_index;
  int scaler_index;
  unsigned int pmatrix_index;
  struct corax_rnode_s *left;
  struct corax_rnode_s *right;
  struct corax_rnode_s *parent;
  void *data;
} corax_rnode_t;

typedef struct corax_rtree_s {
  unsigned int tip_count;
  unsigned int inner_count;
  unsigned int edge_count;
  corax_rnode_t **nodes;
  corax_rnode_t *root;
} corax_rtree_t;

void corax_rtree_destroy(corax_rtree_t *tree, void (*cb_destroy)(void *));

corax_utree_t *corax_rtree_unroot(corax_rtree_t *tree);

/**
 *  C++ wrapper around the libpll corax_rtree_t structure
 *  to represent a rooted tree
 */
class PLLRootedTree {
public:
  /**
   * Construct from a string that is either a path
   * to a newick file or a newick string
   */
  PLLRootedTree(const std::string &str, bool isFile = true);

  /**
   *  Construct a random tree from a set of taxa labels
   */
  PLLRootedTree(const std::unordered_set<std::string> &labels);

  // forbid copy and move
  PLLRootedTree(const PLLRootedTree &) = delete;
  PLLRootedTree &operator=(const PLLRootedTree &) = delete;
  PLLRootedTree(PLLRootedTree &&) = delete;
  PLLRootedTree &operator=(PLLRootedTree &&) = delete;
  ~PLLRootedTree() = default;

  /**
   *  Construct a tree from either a path to a newick file
   *  or a newick string.
   *  We first try to open it as a file path, and if it fails, as
   *  a newick string
   */
  static std::unique_ptr<PLLRootedTree>
  buildFromStrOrFile(const std::string &strOrFile);

  /**
   *  Construct a rooted tree from outgroup->back
   */
  static std::unique_ptr<PLLRootedTree>
  buildFromOutgroup(corax_unode_t *outgroup);
  static std::string getRootedNewickFromOutgroup(corax_unode_t *outgroup);

  /**
   *  Tree comparison
   */
  bool operator==(const PLLRootedTree &other) const {
    return areIsomorphic(*this, other);
  }

  /**
   *  Tree dimensions
   */
  unsigned int getNodeNumber() const;
  unsigned int getLeafNumber() const;
  unsigned int getInnerNodeNumber() const;

  /**
   *  Node access
   */
  corax_rnode_t *getRoot() const;
  corax_rnode_t *getAnyInnerNode() const;
  corax_rnode_t *getNode(unsigned int nodeIndex) const;
  corax_rnode_t *getParent(unsigned int nodeIndex) const;
  corax_rnode_t *getNeighbor(unsigned int nodeIndex) const;

  /**
   *  Labels
   */
  std::unordered_set<std::string> getLabels(bool leavesOnly) const;
  static void getLeafLabelsUnder(corax_rnode_t *node,
                                 std::unordered_set<std::string> &labels);

  /**
   *  Get a mapping from leaf label to integer
   */
  StringToUint getLeafLabelToId() const;

  /**
   *  Save the tree in the newick format to fileName
   */
  void save(const std::string &fileName, bool append = false) const;

  /**
   *  Convert the tree into a newick string
   */
  std::string getNewickString() const;

  /**
   *  Replace non-positive branch lengths with stdBL
   */
  void setMissingBranchLengths(double stdBL = DEFAULT_SPECIES_BL);

  /**
   *  Set all branch lengths to stdBL
   */
  void equalizeBranchLengths(double stdBL = DEFAULT_SPECIES_BL);

  /**
   *  Change the label of the node indexed with nodeIndex
   */
  void setLabel(unsigned int nodeIndex, const std::string &label);

  /**
   *  Rename internal nodes having invalidated, missing or duplicated names
   */
  void ensureUniqueLabels(
      const std::unordered_set<corax_rnode_t *> *nodesToInvalidate = nullptr);

  /**
   *  Fixed clades
   */
  void setFixedClades(const std::vector<std::string> &speciesToFixedCladeLabel);
  std::unordered_set<std::string> getFixedCladeLabels() const;
  bool hasFixedClades() const { return !_speciesToFixedCladeLabel.empty(); }

  void moveFixedCladeLabel(corax_rnode_t *from, corax_rnode_t *to);
  bool isFixedClade(corax_rnode_t *node) const;

  /**
   *  Direct access to the libpll structure
   */
  corax_rtree_t *getRawPtr() { return _tree.get(); }
  const corax_rtree_t *getRawPtr() const { return _tree.get(); }

  /**
   *  C++11 range for accessing nodes
   */
  CArrayRange<corax_rnode_t *> getLeaves() const;
  CArrayRange<corax_rnode_t *> getInnerNodes() const;
  CArrayRange<corax_rnode_t *> getNodes() const;

  /**
   *  Create a vector of nodes, such that a node always comes after
   *  its children
   */
  std::vector<corax_rnode_t *> getPostOrderNodes() const;

  /**
   *  Open unlabelledNewickFile as a rooted tree and ensure that
   *  all its nodes have a unique label. Stores the result into
   *  labelledNewickFile (can be equal to unlabelledNewickFile)
   */
  static void labelRootedTree(const std::string &unlabelledNewickFile,
                              const std::string &labelledNewickFile);
  static void setSon(corax_rnode_t *parent, corax_rnode_t *newSon, bool left);

  /**
   * Get lowest common ancestor
   * First call is O(n^2), and all next calls O(1)
   */
  corax_rnode_t *getLCA(corax_rnode_t *n1, corax_rnode_t *n2);
  corax_rnode_t *getLCA(unsigned int nodeIndex1, unsigned int nodeIndex2);

  /**
   * Return true if n1 is an ancestor of n2
   * First call is O(n^2), and all next calls O(1)
   */
  bool isAncestorOf(unsigned int nodeIndex1, unsigned int nodeIndex2);

  /**
   * Return true if either one of n1 or n2 is parent of another
   * First call is O(n^2), and all next calls O(1)
   */
  bool areParents(corax_rnode_t *n1, corax_rnode_t *n2);

  void onSpeciesTreeChange(
      const std::unordered_set<corax_rnode_t *> *nodesToInvalidate);

  std::vector<bool> &getParentsCache(corax_rnode_t *n1);
  std::vector<bool> &getAncestorssCache(corax_rnode_t *n1);

  void buildLCACache();

  /**
   *  Compute and return a mapping between labels and
   *  unique IDs, such that the mapping does
   *  not depend on the internal indices (to be sure
   *  that the IDs are the same for different processes
   *  working together)
   */
  StringToUint getDeterministicLabelToId() const;
  std::vector<std::string> getDeterministicIdToLabel() const;

  /**
   *  Build a consensus tree from a list of strings representing
   *  either a newick file or a newick string.
   */
  static std::string
  buildConsensusTree(const std::vector<std::string> &strOrFiles,
                     double threshold = 0.51);

  /**
   *  Return a mapping from the nodes IDs of this tree
   *  and the input tree. Both trees must have the same
   *  leaf labels and topology.
   */
  std::vector<unsigned int>
  getNodeIndexMapping(const PLLRootedTree &otherTree) const;

  std::unordered_map<std::string, corax_rnode_t *>
  getLabelToNode(bool leafOnly) const;

  bool areNodeIndicesParallelConsistent() const;

  std::vector<corax_rnode_t *> getOrderedSpeciations() const;

  size_t getTreeHash(bool useLeafHash = true) const;

private:
  std::unique_ptr<corax_rtree_t, void (*)(corax_rtree_t *)> _tree;

  struct LCACache {
    // vectors are indexed with rnodes indices
    // lcas[n1][n2] == lca(n1, n2) in the tree
    // parents[n1][n2] is true if n2 is an ancestor
    //   of n1 or n1 an ancestor of n2
    // ancestors[n1][n2] is true if n2 is ancestor of n1
    std::vector<std::vector<corax_rnode_t *>> lcas;
    std::vector<std::vector<bool>> parents;
    std::vector<std::vector<bool>> ancestors;
  };
  std::unique_ptr<LCACache> _lcaCache;

  std::vector<std::string> _speciesToFixedCladeLabel;

  static corax_rtree_t *
  buildRandomTree(const std::unordered_set<std::string> &leafLabels);

  static bool areIsomorphic(const PLLRootedTree &t1, const PLLRootedTree &t2);
};
