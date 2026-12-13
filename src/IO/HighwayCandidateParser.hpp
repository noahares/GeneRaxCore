#pragma once

#include <iostream>

#include <util/types.hpp>

class PLLRootedTree;

struct Highway {
  corax_rnode_t *src;
  corax_rnode_t *dest;
  double proba;
  Highway() : src(nullptr), dest(nullptr), proba(0.0) {}
  Highway(corax_rnode_t *src, corax_rnode_t *dest, double proba = 0.01)
      : src(src), dest(dest), proba(proba) {}
  friend std::ostream &operator<<(std::ostream &os, const Highway &h);
  bool operator==(const Highway &other) const {
    return src == other.src && dest == other.dest;
  }
};

/**
 *  Functions to parse a file containing a list of candidate
 *  transfer highways to test. Example file:
 *
 *  from1,to1
 *  from2,to2
 *  from3,to3,rate
 */
class HighwayCandidateParser {
public:
  HighwayCandidateParser() = delete;
  static std::vector<Highway> parse(const std::string &candidateFile,
                                    PLLRootedTree &speciesTree);
};
