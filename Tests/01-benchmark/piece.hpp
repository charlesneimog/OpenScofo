/*
    Copyright (c) 2024-2026 Charles K. Neimog
    SPDX-License-Identifier: GPL-3.0-or-later
*/

#pragma once

#include <filesystem>
#include <map>
#include <string>
#include <vector>

namespace benchmark {
namespace fs = std::filesystem;

struct Piece {
    std::string Name;
    fs::path JsonPath;
    fs::path ScorePath;
    fs::path AudioDirectory;
    int SampleRate = 0;
    std::vector<float> Samples;
    std::map<int, double> Expected;
};

void LoadPiece(Piece &P, const fs::path &Recording = {});
void LoadWav(Piece &P, const fs::path &Path);
} // namespace benchmark
