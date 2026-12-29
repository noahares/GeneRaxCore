#pragma once

#include <memory>

#include "LibpllException.hpp"
#include "Model.hpp"
#include <util/types.hpp>

typedef unsigned long long corax_state_t;

bool isStrNumeric(const std::string &str);
bool isStrSpecial(const std::string &str);

char *corax_rtree_export_newick(const corax_rnode_t *root,
                                char *(*cb_serialize)(const corax_rnode_t *));

struct PLLSequence {
  char *label;
  char *seq;
  unsigned int len;
  PLLSequence(char *label, char *seq, unsigned int len)
      : label(label), seq(seq), len(len) {}
  ~PLLSequence() {
    free(label);
    free(seq);
  }
};
using PLLSequencePtr = std::unique_ptr<PLLSequence>;
using PLLSequencePtrs = std::vector<PLLSequencePtr>;
using SuperMatrix = std::unordered_map<std::string, std::string>;

class LibpllParsers {
public:
  LibpllParsers() = delete;

  static corax_utree_t *readUnrootedFromFile(const std::string &newickFile);
  static corax_utree_t *readUnrootedFromStr(const std::string &newickString);
  static corax_rtree_t *readRootedFromFile(const std::string &newickFile);
  static corax_rtree_t *readRootedFromStr(const std::string &newickString);
  static void parseMSA(const std::string &alignmentFilename,
                       const corax_state_t *stateMap,
                       PLLSequencePtrs &sequences, unsigned int *&weights);

  static unsigned int getMSALength(const std::string &alignmentFilename,
                                   const std::string &modelStrOrFilename);
  /**
   *  Length of MSA * ratio of non-gap characters
   */
  static double getMSAEntropy(const std::string &alignmentFilename,
                              const std::string &modelStrOrFilename);
  static void fillLeavesFromUtree(const corax_utree_t *utree,
                                  std::unordered_set<std::string> &leaves);
  static void fillLeavesFromRtree(const corax_rtree_t *rtree,
                                  std::unordered_set<std::string> &leaves);

  /**
   *  return false if could not open the alignment
   */
  static bool fillLabelsFromAlignment(const std::string &alignmentFilename,
                                      const std::string &modelStrOrFilename,
                                      std::unordered_set<std::string> &leaves);

  static bool areLabelsValid(const std::unordered_set<std::string> &labels);

  static void saveUtree(const corax_unode_t *root, const std::string &fileName,
                        bool append = false);
  static void saveRtree(const corax_rnode_t *root, const std::string &fileName,
                        bool append = false);
  static void getUnodeNewickString(const corax_unode_t *rnode,
                                   std::string &newick);
  static void getRtreeHierarchicalString(const corax_rtree_t *rtree,
                                         std::string &newick);
  static std::unique_ptr<Model> getModel(const std::string &modelStrOrFilename);
  static void writeSuperMatrixFasta(const SuperMatrix &superMatrix,
                                    const std::string &outputFile);

private:
  /**
   *  parse sequences and pattern weights from fasta file
   *  @param fasta_file Input file
   *  @param stateMap state std::map
   *  @param sequences Compressed (each site appears only once) sequences
   *  @param weights Pattern weights
   */
  static void parseFasta(const char *fasta_file, const corax_state_t *stateMap,
                         PLLSequencePtrs &sequences, unsigned int *&weights);

  /**
   *  parse sequences and pattern weights from phylip file
   *  @param phylip_file Input file
   *  @param stateMap state std::map
   *  @param sequences Compressed (each site appears only once) sequences
   *  @param weights Pattern weights
   */
  static void parsePhylip(const char *phylip_file,
                          const corax_state_t *stateMap,
                          PLLSequencePtrs &sequences, unsigned int *&weights);
};
