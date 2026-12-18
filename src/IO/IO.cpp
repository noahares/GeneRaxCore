#include "IO.hpp"

#include <algorithm>
#include <cctype>

namespace IO {

bool isBlanck(const std::string &str) {
  return str.empty() ||
         std::all_of(str.begin(), str.end(),
                     [](unsigned char c) { return std::isspace(c); });
}

void removeSpaces(std::string &str) {
  str.erase(std::remove_if(str.begin(), str.end(),
                           [](unsigned char c) { return std::isspace(c); }),
            str.end());
}

} // namespace IO
