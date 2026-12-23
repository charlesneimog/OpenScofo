/*
    Copyright (c) 2024-2026 Charles K. Neimog
    SPDX-License-Identifier: GPL-3.0-or-later
*/

#include "piece.hpp"
#include <AudioFile.h>
#include <nlohmann/json.hpp>

#define MINIMP3_IMPLEMENTATION
#include <minimp3_ex.h>

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <utility>

namespace benchmark {
using Json = nlohmann::json;

void LoadWav(Piece &P, const fs::path &Path) {
    AudioFile<float> Audio;
    if (!Audio.load(Path.string()) || Audio.getNumChannels() == 0 || Audio.getNumSamplesPerChannel() == 0) {
        throw std::runtime_error("Could not load WAV: " + Path.string());
    }
    P.SampleRate = Audio.getSampleRate();
    P.Samples = std::move(Audio.samples[0]);
}

// ─────────────────────────────────────
static void LoadMp3(Piece &P, const fs::path &Path) {
    mp3dec_t Decoder;
    mp3dec_file_info_t Info{};
    mp3dec_init(&Decoder);
    const int Error = mp3dec_load(&Decoder, Path.string().c_str(), &Info, nullptr, nullptr);
    std::unique_ptr<mp3d_sample_t, decltype(&std::free)> Buffer(Info.buffer, &std::free);
    if (Error != 0 || !Buffer || Info.channels <= 0 || Info.hz <= 0 || Info.samples == 0) {
        throw std::runtime_error("Could not load MP3: " + Path.string());
    }
    P.SampleRate = Info.hz;
    P.Samples.resize(Info.samples / Info.channels);
    for (size_t i = 0; i < P.Samples.size(); ++i) {
        P.Samples[i] = static_cast<float>(Buffer.get()[i * Info.channels]) / 32768.0f;
    }
}

// ─────────────────────────────────────
void LoadPiece(Piece &P, const fs::path &Recording) {
    std::ifstream File(P.JsonPath);
    if (!File) {
        throw std::runtime_error("Could not open annotations: " + P.JsonPath.string());
    }
    Json Annotations;
    File >> Annotations;

    const fs::path AudioPath =
        Recording.empty() ? P.AudioDirectory / Annotations.at("audio").get<std::string>() : Recording;
    if (AudioPath.extension() == ".wav") {
        LoadWav(P, AudioPath);
    } else if (AudioPath.extension() == ".mp3") {
        LoadMp3(P, AudioPath);
    } else {
        throw std::runtime_error("Unsupported audio format: " + AudioPath.string());
    }
    if (P.SampleRate <= 0 || P.Samples.empty()) {
        throw std::runtime_error("Invalid audio: " + AudioPath.string());
    }

    for (const Json &Event : Annotations.at("events")) {
        const int Position = Event.at("event").get<int>();
        const double Timestamp = Event.at("timestamp_seconds").get<double>();
        if (Position <= 0 || !std::isfinite(Timestamp) || Timestamp < 0.0) {
            throw std::runtime_error("Invalid event annotation: " + P.JsonPath.string());
        }
        if (!P.Expected.emplace(Position, Timestamp).second) {
            throw std::runtime_error("Duplicate event annotation: " + P.JsonPath.string());
        }
    }
    if (P.Expected.empty()) {
        throw std::runtime_error("No annotated events: " + P.JsonPath.string());
    }
}

} // namespace benchmark
