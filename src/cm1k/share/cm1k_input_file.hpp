#ifndef CM1K_INPUT_FILE_HPP
#define CM1K_INPUT_FILE_HPP

#include <fstream>
#include <string>

namespace cm1k {

// Opens an input file of a case (Namelist::input_path gives the path). Throws with the path, the reason
// and where the files of a case that is not public come from.
std::ifstream open_input_file(const std::string& path);

} // namespace cm1k

#endif
