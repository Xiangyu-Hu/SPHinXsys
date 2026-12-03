#pragma once
#include <cstdint>
#include <string>
#include <vector>

std::string sha256_hex(const std::vector<uint8_t> &data);
std::string sha256_file_hex(const std::string &path);
