#include "cm1k_input_file.hpp"

#include <cerrno>
#include <cstring>
#include <filesystem>
#include <stdexcept>

namespace cm1k {

std::ifstream open_input_file(const std::string& path) {
  errno = 0;
  std::ifstream f(path);
  std::error_code none;
  std::string why;
  if (!f) why = errno ? std::strerror(errno) : "it cannot be opened";
  else if (std::filesystem::is_directory(path, none)) why = "it is a directory";
  else if (f.peek() == std::ifstream::traits_type::eof()) why = "it is empty";
  if (!why.empty())
    throw std::runtime_error("cm1k: cannot read the input file '" + path + "': " + why + ". cm1k looks for input files in the directory input_dir "
                             "(cm1k_run --input-dir DIR, or &cm1k input_dir = 'DIR'), and without it next to the namelist. The files of some cases are not public "
                             "and not part of cm1k: docs/MAGPIE.md says which and whom to ask");
  f.clear();
  return f;
}

} // namespace cm1k
