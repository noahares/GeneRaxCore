#include "PLLRootedTree.hpp"

#include <algorithm>
#include <cassert>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>

#include "PLLUnrootedTree.hpp"
#include <IO/LibpllParsers.hpp>
#include <maths/Random.hpp>
#include <parallelization/ParallelContext.hpp>

static char *xstrdup(const char *s) {
  size_t len = strlen(s);
  char *p = (char *)malloc(len + 1);
  return strcpy(p, s);
}

static void dealloc_data(corax_rnode_t *node, void (*cb_destroy)(void *)) {
  if (node->data) {
    if (cb_destroy) {
      cb_destroy(node->data);
    }
  }
}

void corax_rtree_destroy(corax_rtree_t *tree, void (*cb_destroy)(void *)) {
  /* deallocate all nodes */
  for (unsigned int i = 0; i < tree->tip_count + tree->inner_count; ++i) {
    corax_rnode_t *node = tree->nodes[i];
    dealloc_data(node, cb_destroy);
    free(node->label);
    free(node);
  }
  /* deallocate tree structure */
  free(tree->nodes);
  free(tree);
}

static void fill_nodes_recursive(corax_rnode_t *node, corax_rnode_t **array,
                                 unsigned int array_size,
                                 unsigned int *tip_index,
                                 unsigned int *inner_index) {
  unsigned int index;
  unsigned int tip_count = (array_size + 1) / 2;
  if (!node->left) {
    /* tip node */
    index = *tip_index;
    node->node_index = node->clv_index = node->pmatrix_index = index;
    node->scaler_index = CORAX_SCALE_BUFFER_NONE;
    *tip_index += 1;
  } else {
    /* inner node */
    fill_nodes_recursive(node->left, array, array_size, tip_index, inner_index);
    fill_nodes_recursive(node->right, array, array_size, tip_index,
                         inner_index);
    index = *inner_index;
    node->node_index = node->clv_index = node->pmatrix_index = index;
    node->scaler_index = index - tip_count;
    *inner_index += 1;
  }
  assert(index < array_size);
  array[index] = node;
}

/**
 *  Recursively fill the vector leftFirst, that indicates
 *  whether we should traverse the left node or the right node
 *  first when traversing the tree top down with an order based
 *  on the tip labels (used in areIsomorphicAux)
 */
static std::string orderChildren(corax_rnode_t *node,
                                 std::vector<bool> &leftFirst) {
  if (!node->left) {
    return std::string(node->label);
  }
  auto labelLeft = orderChildren(node->left, leftFirst);
  auto labelRight = orderChildren(node->right, leftFirst);
  if (labelLeft < labelRight) {
    leftFirst.at(node->node_index) = true;
    return labelLeft;
  } else {
    leftFirst.at(node->node_index) = false;
    return labelRight;
  }
}

/**
 *  Return true if the nodes node1 and node2 are isomorphic
 *  leftFirst1 and leftFirst2 must be filled in advance with
 *  the orderChildren function
 */
static bool areIsomorphicAux(corax_rnode_t *node1, corax_rnode_t *node2,
                             const std::vector<bool> &leftFirst1,
                             const std::vector<bool> &leftFirst2) {
  // at least one is a leaf
  if (!node1->left || !node2->left) {
    if (node1->left || node2->left) {
      return false; // only one is a leaf
    }
    return std::strcmp(node1->label, node2->label) == 0;
  }
  // both are internal nodes
  auto l1 = node1->left;
  auto r1 = node1->right;
  if (!leftFirst1.at(node1->node_index)) {
    std::swap(l1, r1);
  }
  auto l2 = node2->left;
  auto r2 = node2->right;
  if (!leftFirst2.at(node2->node_index)) {
    std::swap(l2, r2);
  }
  return areIsomorphicAux(l1, l2, leftFirst1, leftFirst2) &&
         areIsomorphicAux(r1, r2, leftFirst1, leftFirst2);
}

bool PLLRootedTree::areIsomorphic(const PLLRootedTree &t1,
                                  const PLLRootedTree &t2) {
  if (t1.getNodeNumber() != t2.getNodeNumber()) {
    return false;
  }
  auto root1 = t1.getRoot();
  auto root2 = t2.getRoot();
  std::vector<bool> leftFirst1(t1.getNodeNumber(), false);
  std::vector<bool> leftFirst2(t2.getNodeNumber(), false);
  orderChildren(root1, leftFirst1);
  orderChildren(root2, leftFirst2);
  return areIsomorphicAux(root1, root2, leftFirst1, leftFirst2);
}

void PLLRootedTree::setSon(corax_rnode_t *parent, corax_rnode_t *newSon,
                           bool left) {
  newSon->parent = parent;
  if (left) {
    parent->left = newSon;
  } else {
    parent->right = newSon;
  }
}

static corax_rnode_t *createNode(const std::string &label,
                                 std::vector<corax_rnode_t *> &allNodes) {
  corax_rnode_t *node =
      static_cast<corax_rnode_t *>(calloc(1, sizeof(corax_rnode_t)));
  node->label = nullptr;
  if (label.size()) {
    node->label = xstrdup(label.c_str());
  }
  node->length = DEFAULT_SPECIES_BL;
  node->node_index = static_cast<unsigned int>(allNodes.size());
  node->left = nullptr;
  node->right = nullptr;
  node->parent = nullptr;
  node->data = nullptr;
  allNodes.push_back(node);
  return node;
}

static void destroyNodeData(void *) {}

void rtreeDestroy(corax_rtree_t *rtree) {
  if (rtree) {
    corax_rtree_destroy(rtree, destroyNodeData);
  }
}

static corax_rtree_t *buildRtree(const std::string &str, bool isFile) {
  if (isFile) {
    return LibpllParsers::readRootedFromFile(str);
  } else {
    return LibpllParsers::readRootedFromStr(str);
  }
}

static corax_rtree_t *
buildRandomRtree(const std::unordered_set<std::string> &labels) {
  // get leaf labels in deterministic order
  std::vector<std::string> leafLabels(labels.begin(), labels.end());
  std::sort(leafLabels.begin(), leafLabels.end());
  assert(leafLabels.size() >= 3);
  // create nodes
  corax_rnode_t *root = nullptr;
  std::vector<corax_rnode_t *> allNodes;
  for (const auto &label : leafLabels) {
    if (allNodes.empty()) {
      root = createNode(label, allNodes);
      continue;
    }
    unsigned int randId = Random::getUInt() % allNodes.size();
    auto brother = allNodes[randId];
    auto parent = createNode("", allNodes);
    auto node = createNode(label, allNodes);
    auto grandpa = brother->parent;
    if (grandpa) {
      PLLRootedTree::setSon(grandpa, parent, grandpa->left == brother);
    } else {
      root = parent;
    }
    bool isLeft = Random::getBool();
    PLLRootedTree::setSon(parent, brother, isLeft);
    PLLRootedTree::setSon(parent, node, !isLeft);
  }
  unsigned int tip_count = leafLabels.size();
  unsigned int node_count = allNodes.size();
  // create rtree and fill it with the nodes
  auto rtree = static_cast<corax_rtree_t *>(malloc(sizeof(corax_rtree_t)));
  rtree->root = root;
  rtree->nodes = static_cast<corax_rnode_t **>(
      malloc(sizeof(corax_rnode_t *) * node_count));
  unsigned int tip_index = 0;
  unsigned int inner_index = tip_count;
  fill_nodes_recursive(root, rtree->nodes, node_count, &tip_index,
                       &inner_index);
  assert(tip_index == tip_count);
  assert(inner_index == node_count);
  rtree->tip_count = tip_count;
  rtree->inner_count = node_count - tip_count;
  rtree->edge_count = node_count - 1;
  return rtree;
}

PLLRootedTree::PLLRootedTree(const std::string &str, bool isFile,
                             bool keepInnerLabels)
    : _tree(buildRtree(str, isFile), rtreeDestroy) {
  initLabels(keepInnerLabels);
  setMissingBranchLengths();
}

PLLRootedTree::PLLRootedTree(const std::unordered_set<std::string> &labels)
    : _tree(buildRandomRtree(labels), rtreeDestroy) {
  initLabels();
  setMissingBranchLengths();
}

std::unique_ptr<PLLRootedTree>
PLLRootedTree::buildFromStrOrFile(const std::string &strOrFile) {
  bool isFile = !std::ifstream(strOrFile).fail();
  return std::make_unique<PLLRootedTree>(strOrFile, isFile);
}

std::string
PLLRootedTree::getRootedNewickFromOutgroup(corax_unode_t *outgroup) {
  auto rootedNewick = std::string("(");
  auto temp = PLLUnrootedTree::getSubtreeString(outgroup->back);
  auto begin = temp.find_first_of('(') + 1;
  auto end = temp.find_last_of(')') - 1;
  rootedNewick += temp.substr(begin, end);
  rootedNewick += ");";
  return rootedNewick;
}

std::unique_ptr<PLLRootedTree>
PLLRootedTree::buildFromOutgroup(corax_unode_t *outgroup) {
  auto rootedNewick = getRootedNewickFromOutgroup(outgroup);
  return std::make_unique<PLLRootedTree>(rootedNewick, false);
}

void PLLRootedTree::save(const std::string &fileName, bool append) const {
  LibpllParsers::saveRtree(_tree->root, fileName, append);
}

std::string PLLRootedTree::getNewickString() const {
  char *newickStr = corax_rtree_export_newick(_tree.get()->root, 0);
  auto newick = std::string(newickStr);
  free(newickStr);
  return newick;
}

void PLLRootedTree::initLabels(bool keepInnerLabels) {
  std::unordered_set<std::string> seenLabels;
  // leaf labels: check uniqueness and content
  for (auto node : getLeaves()) {
    auto label = (node->label) ? std::string(node->label) : "";
    if (isStrSpecial(label) || !seenLabels.insert(label).second) {
      throw LibpllException("Invalid or duplicate label ", label);
    }
  }
  // inner labels: keep non-numeric if all of them are good
  if (keepInnerLabels) {
    return;
  }
  assert(!hasFixedClades());
  _speciesToFixedCladeLabel.resize(getNodeNumber());
  for (auto node : getInnerNodes()) {
    auto label = (node->label) ? std::string(node->label) : "";
    if (!label.empty() && !isStrNumeric(label)) {
      if (isStrSpecial(label) || !seenLabels.insert(label).second) {
        // an invalid or duplicate label, rename all nodes
        _speciesToFixedCladeLabel.clear();
        break;
      }
      // temporarily fix the node to keep its label
      _speciesToFixedCladeLabel[node->node_index] = label;
    }
  }
  ensureUniqueLabels(nullptr);
  _speciesToFixedCladeLabel.clear();
}

void PLLRootedTree::setMissingBranchLengths(double stdBL) {
  if (stdBL < 0.0) {
    return;
  }
  for (auto node : getNodes()) {
    if (node->length <= 0.0) {
      node->length = stdBL;
    }
  }
}

void PLLRootedTree::equalizeBranchLengths(double stdBL) {
  for (auto node : getNodes()) {
    node->length = stdBL;
  }
}

static void setNodeLabel(corax_rnode_t *node, const std::string &label) {
  free(node->label);
  node->label = xstrdup(label.c_str());
}

void PLLRootedTree::setLabel(unsigned int nodeIndex, const std::string &label) {
  setNodeLabel(getNode(nodeIndex), label);
}

void PLLRootedTree::ensureUniqueLabels(
    const std::unordered_set<corax_rnode_t *> *nodesToInvalidate) {
  // the nodes affected by changes in the tree topology
  std::unordered_set<corax_rnode_t *> invalidatedNodes;
  if (nodesToInvalidate) {
    assert(nodesToInvalidate->size());
    for (auto node : *nodesToInvalidate) {
      while (node) {
        invalidatedNodes.insert(node);
        node = node->parent;
      }
    }
  }
  // init seenLabels with fixed clade labels
  auto seenLabels = getFixedCladeLabels();
  // the leftmost leaf label for each node
  std::vector<std::string> anyLeafLabel(getNodeNumber());
  // traverse the tree and rename inner nodes if needed
  for (auto node : getPostOrderNodes()) {
    // set the leftmost leaf label
    if (!node->left) {
      anyLeafLabel[node->node_index] = std::string(node->label);
    } else {
      anyLeafLabel[node->node_index] = anyLeafLabel[node->left->node_index];
    }
    // check the node and the node label
    if (!isFixedClade(node)) {
      auto label = (node->label) ? std::string(node->label) : "";
      bool isInvalid = !nodesToInvalidate;
      isInvalid |= (invalidatedNodes.find(node) != invalidatedNodes.end());
      isInvalid |= (seenLabels.find(label) != seenLabels.end());
      if (isInvalid) {
        // we need to assign a new label
        unsigned int index = 0; // against collisions with a similar label
        std::string prefix = "Node_";
        prefix += anyLeafLabel[node->left->node_index];
        prefix += "_";
        prefix += anyLeafLabel[node->right->node_index];
        do {
          label = prefix + "_" + std::to_string(index);
          index++;
        } while (seenLabels.find(label) != seenLabels.end());
        setNodeLabel(node, label);
      }
      // add the current node label to seenLabels
      assert(!label.empty());
      seenLabels.insert(label);
    }
  }
}

void PLLRootedTree::setFixedClades(
    const std::vector<std::string> &speciesToFixedCladeLabel) {
  assert(speciesToFixedCladeLabel.size() == 0 ||
         speciesToFixedCladeLabel.size() == getNodeNumber());
  _speciesToFixedCladeLabel = speciesToFixedCladeLabel;
  // keep user-provided labels only for the fixed clades
  ensureUniqueLabels(nullptr);
}

std::unordered_set<std::string> PLLRootedTree::getFixedCladeLabels() const {
  std::unordered_set<std::string> fixedCladeLabels;
  for (auto node : getNodes()) {
    if (isFixedClade(node)) {
      fixedCladeLabels.insert(std::string(node->label));
    }
  }
  return fixedCladeLabels;
}

void PLLRootedTree::moveFixedCladeLabel(corax_rnode_t *from,
                                        corax_rnode_t *to) {
  assert(from != to);
  assert(from->left && to->left);
  assert(hasFixedClades());
  auto fixedCladeLabel = _speciesToFixedCladeLabel[from->node_index];
  _speciesToFixedCladeLabel[to->node_index] = fixedCladeLabel;
  _speciesToFixedCladeLabel[from->node_index] = "";
  setNodeLabel(to, fixedCladeLabel);
  setNodeLabel(from, "");
}

bool PLLRootedTree::isFixedClade(corax_rnode_t *node) const {
  return !node->left || (!_speciesToFixedCladeLabel.empty() &&
                         !_speciesToFixedCladeLabel[node->node_index].empty());
}

void PLLRootedTree::labelRootedTree(const std::string &unlabelledNewickFile,
                                    const std::string &labelledNewickFile) {
  PLLRootedTree tree(unlabelledNewickFile);
  tree.save(labelledNewickFile);
}

CArrayRange<corax_rnode_t *> PLLRootedTree::getLeaves() const {
  return CArrayRange<corax_rnode_t *>(_tree->nodes, getLeafNumber());
}

CArrayRange<corax_rnode_t *> PLLRootedTree::getInnerNodes() const {
  return CArrayRange<corax_rnode_t *>(_tree->nodes + getLeafNumber(),
                                      getInnerNodeNumber());
}

CArrayRange<corax_rnode_t *> PLLRootedTree::getNodes() const {
  return CArrayRange<corax_rnode_t *>(_tree->nodes, getNodeNumber());
}

unsigned int PLLRootedTree::getNodeNumber() const {
  return getLeafNumber() + getInnerNodeNumber();
}

unsigned int PLLRootedTree::getLeafNumber() const { return _tree->tip_count; }

unsigned int PLLRootedTree::getInnerNodeNumber() const {
  return _tree->inner_count;
}

corax_rnode_t *PLLRootedTree::getRoot() const { return _tree->root; }

corax_rnode_t *PLLRootedTree::getNode(unsigned int nodeIndex) const {
  return _tree->nodes[nodeIndex];
}

corax_rnode_t *PLLRootedTree::getParent(unsigned int nodeIndex) const {
  return getNode(nodeIndex)->parent;
}

corax_rnode_t *PLLRootedTree::getNeighbor(unsigned int nodeIndex) const {
  auto node = getNode(nodeIndex);
  auto parent = node->parent;
  assert(parent);
  return parent->left == node ? parent->right : parent->left;
}

corax_rnode_t *PLLRootedTree::getAnyInnerNode() const {
  return getNode(getLeafNumber());
}

void PLLRootedTree::getLeafLabelsUnder(
    corax_rnode_t *node, std::unordered_set<std::string> &labels) {
  if (node->left) {
    getLeafLabelsUnder(node->left, labels);
    getLeafLabelsUnder(node->right, labels);
  } else {
    if (node->label) {
      labels.insert(std::string(node->label));
    }
  }
}

std::unordered_set<std::string>
PLLRootedTree::getLabels(bool leavesOnly) const {
  std::unordered_set<std::string> res;
  for (auto node : (leavesOnly ? getLeaves() : getNodes())) {
    if (node->label) {
      res.insert(node->label);
    }
  }
  return res;
}

StringToUint PLLRootedTree::getLeafLabelToId() const {
  StringToUint map;
  for (auto node : getLeaves()) {
    map.insert({std::string(node->label), node->node_index});
  }
  return map;
}

static void fillPostOrder(corax_rnode_t *node,
                          std::vector<corax_rnode_t *> &nodes) {
  if (node->left) {
    fillPostOrder(node->left, nodes);
    fillPostOrder(node->right, nodes);
  }
  nodes.push_back(node);
}

std::vector<corax_rnode_t *> PLLRootedTree::getPostOrderNodes() const {
  std::vector<corax_rnode_t *> nodes;
  fillPostOrder(getRoot(), nodes);
  return nodes;
}

void PLLRootedTree::onSpeciesTreeChange(
    const std::unordered_set<corax_rnode_t *> *nodesToInvalidate) {
  ensureUniqueLabels(nodesToInvalidate); // update inner node labels
  if (_lcaCache) { // update LCA cache if it already exists
    buildLCACache();
  }
}

corax_rnode_t *PLLRootedTree::getLCA(corax_rnode_t *n1, corax_rnode_t *n2) {
  assert(n1 && n2);
  return getLCA(n1->node_index, n2->node_index);
}

corax_rnode_t *PLLRootedTree::getLCA(unsigned int nodeIndex1,
                                     unsigned int nodeIndex2) {
  if (!_lcaCache) {
    buildLCACache();
  }
  return _lcaCache->lcas[nodeIndex1][nodeIndex2];
}

bool PLLRootedTree::isAncestorOf(unsigned int nodeIndex1,
                                 unsigned int nodeIndex2) {
  if (!_lcaCache) {
    buildLCACache();
  }
  return _lcaCache->ancestors[nodeIndex2][nodeIndex1];
}

bool PLLRootedTree::isLineage(unsigned int nodeIndex1,
                              unsigned int nodeIndex2) {
  if (!_lcaCache) {
    buildLCACache();
  }
  return _lcaCache->ancestors[nodeIndex1][nodeIndex2] ||
         _lcaCache->ancestors[nodeIndex2][nodeIndex1];
}

static void fillWithChildren(corax_rnode_t *n1, corax_rnode_t *n2,
                             std::vector<corax_rnode_t *> &n1Lcas) {
  if (!n2) {
    return; // recursion end
  }
  n1Lcas[n2->node_index] = n1;
  fillWithChildren(n1, n2->left, n1Lcas);
  fillWithChildren(n1, n2->right, n1Lcas);
}

/**
 *  The recursion starts with n2 == root and lca == root.
 *  Traverse all nodes from the root to the leaves with n2
 *  to fill n1 LCAs
 */
static void findNodeLCAsRec(corax_rnode_t *n1, corax_rnode_t *n2,
                            corax_rnode_t *lca,
                            const std::vector<bool> &n1Ancestors,
                            std::vector<corax_rnode_t *> &n1Lcas) {
  if (!n2) {
    return; // recursion end
  }
  if (n1 == n2) {
    // n1 is the lca of n1 and all children of n2
    fillWithChildren(n1, n2, n1Lcas);
    return; // recursion end
  }
  if (n1Ancestors[n2->node_index]) {
    // n2 is an ancestor of n1 and thus is the new lca in the recursion
    lca = n2;
  }
  n1Lcas[n2->node_index] = lca;
  findNodeLCAsRec(n1, n2->left, lca, n1Ancestors, n1Lcas);
  findNodeLCAsRec(n1, n2->right, lca, n1Ancestors, n1Lcas);
}

static void findNodeAncestors(corax_rnode_t *n1,
                              std::vector<corax_rnode_t *> &n1Lcas,
                              std::vector<bool> &n1Ancestors) {
  // from n1, ascend to the root to fill n1 ancestors
  auto n2 = n1;
  auto root = n2;
  while (n2) {
    n1Ancestors[n2->node_index] = true;
    root = n2;
    n2 = n2->parent;
  }
  // from the root, descend to all the leaves to fill n1 LCAs
  findNodeLCAsRec(n1, root, root, n1Ancestors, n1Lcas);
}

void PLLRootedTree::buildLCACache() {
  // reinit the cache
  _lcaCache = std::make_unique<LCACache>();
  // fill lcas and ancestors
  auto N = getNodeNumber();
  _lcaCache->lcas.resize(N, std::vector<corax_rnode_t *>(N, nullptr));
  _lcaCache->ancestors.resize(N, std::vector<bool>(N, false));
  for (auto n : getNodes()) {
    findNodeAncestors(n, _lcaCache->lcas[n->node_index],
                      _lcaCache->ancestors[n->node_index]);
  }
}

StringToUint PLLRootedTree::getDeterministicLabelToId() const {
  StringToUint res;
  auto v = getDeterministicIdToLabel();
  for (unsigned int i = 0; i < v.size(); ++i) {
    res[v[i]] = i;
  }
  return res;
}

std::vector<std::string> PLLRootedTree::getDeterministicIdToLabel() const {
  std::vector<std::string> labels;
  for (auto node : getNodes()) {
    labels.push_back(std::string(node->label));
  }
  std::sort(labels.begin(), labels.end());
  return labels;
}

std::vector<unsigned int>
PLLRootedTree::getNodeIndexMapping(const PLLRootedTree &otherTree) const {
  assert(otherTree.getNodeNumber() == getNodeNumber());
  std::map<std::string, corax_rnode_t *> otherTreeLabelToNode;
  for (auto node : otherTree.getLeaves()) {
    std::string label(node->label);
    otherTreeLabelToNode[label] = node;
  }
  std::vector<unsigned int> mapping(getNodeNumber(), 0);
  for (auto node : this->getPostOrderNodes()) {
    corax_rnode_t *otherNode = nullptr;
    if (!node->left) {
      // leaf case
      std::string label(node->label);
      otherNode = otherTreeLabelToNode[label];
    } else {
      auto leftId = node->left->node_index;
      auto rightId = node->right->node_index;
      auto otherLeft = otherTree.getNode(mapping[leftId]);
      auto otherRight = otherTree.getNode(mapping[rightId]);
      assert(otherLeft->parent == otherRight->parent);
      otherNode = otherLeft->parent;
    }
    mapping[node->node_index] = otherNode->node_index;
  }
  return mapping;
}

static corax_unode_t *rtree_unroot(corax_rnode_t *root, corax_unode_t *back) {
  corax_unode_t *uroot = (corax_unode_t *)calloc(1, sizeof(corax_unode_t));
  uroot->back = back;
  uroot->label = (root->label) ? xstrdup(root->label) : NULL;
  uroot->length = uroot->back->length;
  if (!root->left) {
    uroot->next = NULL;
    return uroot;
  }
  uroot->next = (corax_unode_t *)calloc(1, sizeof(corax_unode_t));
  uroot->next->next = (corax_unode_t *)calloc(1, sizeof(corax_unode_t));
  uroot->next->next->next = uroot;
  uroot->next->label = uroot->label;
  uroot->next->length = root->left->length;
  uroot->next->back = rtree_unroot(root->left, uroot->next);
  uroot->next->next->label = uroot->label;
  uroot->next->next->length = root->right->length;
  uroot->next->next->back = rtree_unroot(root->right, uroot->next->next);
  return uroot;
}

corax_utree_t *corax_rtree_unroot(corax_rtree_t *tree) {
  corax_rnode_t *root = tree->root;
  corax_rnode_t *new_root;
  corax_unode_t *uroot = (corax_unode_t *)calloc(1, sizeof(corax_unode_t));
  uroot->next = (corax_unode_t *)calloc(1, sizeof(corax_unode_t));
  uroot->next->next = (corax_unode_t *)calloc(1, sizeof(corax_unode_t));
  uroot->next->next->next = uroot;
  uroot->length = root->left->length + root->right->length;
  /* get the first root child that has descendants and make it the new root */
  if (root->left->left) {
    new_root = root->left;
    uroot->back = rtree_unroot(root->right, uroot);
    /* TODO: Need to clean uroot in case of error */
    if (!uroot->back)
      return NULL;
  } else {
    new_root = root->right;
    uroot->back = rtree_unroot(root->left, uroot);
    /* TODO: Need to clean uroot in case of error*/
    if (!uroot->back)
      return NULL;
  }
  uroot->label = (new_root->label) ? xstrdup(new_root->label) : NULL;
  uroot->next->label = uroot->label;
  uroot->next->length = new_root->left->length;
  uroot->next->back = rtree_unroot(new_root->left, uroot->next);
  /* TODO: Need to clean uroot in case of error*/
  if (!uroot->next->back)
    return NULL;
  uroot->next->next->label = uroot->label;
  uroot->next->next->length = new_root->right->length;
  uroot->next->next->back = rtree_unroot(new_root->right, uroot->next->next);
  /* TODO: Need to clean uroot in case of error*/
  if (!uroot->next->next->back)
    return NULL;
  return corax_utree_wraptree(uroot, 0);
}

using LabelNodeIndex = std::pair<std::string, unsigned int>;

bool PLLRootedTree::areNodeIndicesParallelConsistent() const {
  bool ok = true;
  std::vector<LabelNodeIndex> toSort;
  for (auto node : getPostOrderNodes()) {
    toSort.push_back(LabelNodeIndex(node->label, node->node_index));
    ok &= ParallelContext::isUIntEqual(node->node_index);
  }
  std::sort(toSort.begin(), toSort.end());
  for (auto t : toSort) {
    ok &= ParallelContext::isUIntEqual(t.second);
  }
  return ok;
}

struct DatedNode {
  corax_rnode_t *node;
  double date;
  DatedNode() : node(nullptr), date(0.0) {}
  DatedNode(corax_rnode_t *node) : node(node), date(0.0) {} // for leaves
  DatedNode(corax_rnode_t *node, double date) : node(node), date(date) {
    assert(date > 0.0); // negative dates not allowed, zero dates go to leaves
  }
  bool operator<(const DatedNode &other) const {
    if (date == other.date) {
      assert(node->label && other.node->label);
      return strcmp(node->label, other.node->label) < 0;
    }
    return (date && date < other.date) || !other.date;
  }
};

static void fillDatedNodesRec(corax_rnode_t *node, double depth,
                              std::vector<DatedNode> &datedNodes) {
  assert(node->length > 0.0);
  if (!node->left) {
    datedNodes.push_back(DatedNode(node));
  } else {
    depth += node->length;
    datedNodes.push_back(DatedNode(node, depth));
    fillDatedNodesRec(node->left, depth, datedNodes);
    fillDatedNodesRec(node->right, depth, datedNodes);
  }
}

std::vector<corax_rnode_t *> PLLRootedTree::getOrderedSpeciations() const {
  std::vector<corax_rnode_t *> speciations;
  std::vector<DatedNode> datedNodes;
  fillDatedNodesRec(getRoot(), 0.0, datedNodes);
  std::sort(datedNodes.begin(), datedNodes.end());
  for (const auto &datedNode : datedNodes) {
    speciations.push_back(datedNode.node);
  }
  return speciations;
}

std::unordered_map<std::string, corax_rnode_t *>
PLLRootedTree::getLabelToNode(bool leafOnly) const {
  std::unordered_map<std::string, corax_rnode_t *> res;
  for (auto node : getNodes()) {
    if (leafOnly && node->right) {
      continue;
    }
    std::string label = node->label;
    res.insert({label, node});
  }
  return res;
}

std::string
PLLRootedTree::buildConsensusTree(const std::vector<std::string> &strOrFiles,
                                  double threshold) {
  const std::string OUTGROUP_LABEL = "PLLRootedTree_internal_str_for_outgroup";
  std::vector<std::shared_ptr<PLLUnrootedTree>> outgroupTrees;
  for (auto &str : strOrFiles) {
    auto tree = PLLRootedTree::buildFromStrOrFile(str);
    outgroupTrees.push_back(
        PLLUnrootedTree::buildWithOutgroupFromRooted(*tree, OUTGROUP_LABEL));
  }
  // this is the unrooted consensus newick with the outgroup
  auto consensusStr =
      PLLUnrootedTree::buildConsensusTree(outgroupTrees, threshold);
  PLLUnrootedTree consensus(consensusStr, false, true);
  // convert it to rooted consensus string
  auto rootedStr = PLLRootedTree::getRootedNewickFromOutgroup(
      consensus.findLeaf(OUTGROUP_LABEL));
  return rootedStr;
}

static size_t leafHash(corax_rnode_t *leaf) {
  assert(leaf);
  std::hash<std::string> hash_fn;
  return hash_fn(std::string(leaf->label));
}

static size_t getTreeHashRec(corax_rnode_t *node, size_t i, bool useLeafHash) {
  assert(node);
  std::hash<size_t> hash_fn;
  if (i == 0)
    i = 1;
  if (!node->left) {
    if (useLeafHash) {
      return leafHash(node);
    } else {
      return hash_fn(node->node_index);
    }
  }
  auto hash1 = getTreeHashRec(node->left, i + 1, useLeafHash);
  auto hash2 = getTreeHashRec(node->right, i + 1, useLeafHash);
  auto m = std::min(hash1, hash2);
  auto M = std::max(hash1, hash2);
  auto res = hash_fn(m * i + M);
  if (!useLeafHash) {
    res = hash_fn(res * i + node->node_index);
  }
  return res;
}

size_t PLLRootedTree::getTreeHash(bool useLeafHash) const {
  auto res = getTreeHashRec(getRoot(), 0, useLeafHash);
  return res % 100000;
}
