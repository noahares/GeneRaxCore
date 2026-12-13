#include "HighwayCandidateParser.hpp"

#include <fstream>
#include <sstream>

#include <IO/IO.hpp>
#include <IO/Logger.hpp>
#include <parallelization/ParallelContext.hpp>
#include <trees/PLLRootedTree.hpp>

std::ostream &operator<<(std::ostream &os, const Highway &h) {
  os << "(" << h.src->label << " -> " << h.dest->label << ")";
  return os;
}

static bool
readTaxa(std::istringstream &iss, std::vector<Highway> &highways,
         PLLRootedTree &speciesTree,
         const std::unordered_map<std::string, corax_rnode_t *> &labelToNode) {
  double rate = 0.01;
  std::string srcLabel, destLabel;
  if (!std::getline(iss, srcLabel, ',') || !std::getline(iss, destLabel, ',')) {
    Logger::info << "Error: cannot read highway src and dest species"
                 << std::endl;
    return false;
  }
  if (!(iss >> std::ws).eof() &&
      (!(iss >> rate >> std::ws) || rate < 0.0 || !iss.eof())) {
    Logger::info << "Error: cannot read highway rate or it is negative"
                 << std::endl;
    return false;
  }
  auto parseLabel = [&](const std::string &str,
                        std::vector<corax_rnode_t *> &nodes) {
    if (str == "*") {
      for (const auto &p : labelToNode) {
        nodes.push_back(p.second);
      }
    } else {
      auto it = labelToNode.find(str);
      if (it == labelToNode.end() || !speciesTree.isFixedClade(it->second)) {
        Logger::info << "Error: label " << str << " does not correspond to "
                     << "any fixed species clade" << std::endl;
        return false;
      }
      nodes.push_back(it->second);
    }
    return true;
  };
  std::vector<corax_rnode_t *> froms, tos;
  if (!parseLabel(srcLabel, froms) || !parseLabel(destLabel, tos)) {
    return false;
  }
  for (auto from : froms) {
    for (auto to : tos) {
      if (!speciesTree.isAncestorOf(to->node_index, from->node_index)) {
        highways.push_back(Highway(from, to, rate));
      }
    }
  }
  return true;
}

std::vector<Highway>
HighwayCandidateParser::parse(const std::string &candidateFile,
                              PLLRootedTree &speciesTree) {
  std::vector<Highway> candidates;
  auto labelToNode = speciesTree.getLabelToNode(false);
  std::ifstream is(candidateFile);
  if (!is || is.peek() == std::ifstream::traits_type::eof()) {
    Logger::error << "Error: cannot open highways file " << candidateFile
                  << std::endl;
    ParallelContext::abort(1);
  }
  std::string line;
  unsigned int lineNumber = 0;
  while (std::getline(is, line)) {
    lineNumber++;
    if (IO::isBlanck(line)) {
      continue;
    }
    IO::removeSpaces(line);
    if (line[0] == '#') {
      continue;
    }
    std::istringstream iss(line);
    if (!readTaxa(iss, candidates, speciesTree, labelToNode)) {
      Logger::info << "Failed to parse line " << lineNumber
                   << " of the highways file " << candidateFile
                   << "! Continuing with the next line" << std::endl;
    }
  }
  is.close();
  return candidates;
}
