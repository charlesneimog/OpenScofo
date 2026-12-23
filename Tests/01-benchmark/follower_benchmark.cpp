// SPDX-License-Identifier: GPL-3.0-or-later
#include "piece.hpp"
#include <OpenScofo.hpp>
#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace fs = std::filesystem;
using Json = nlohmann::json;
using benchmark::Piece;

const fs::path Root = fs::path(TEST_DATA_DIR) / "01-benchmark";
constexpr int SampleRate = 48000;

struct Options {
    bool Diagnostic = false, Strict = true, WriteFiles = false, GenerateAnnotations = false;
    double Tolerance = 250;
    std::string Recording;
    std::string Protocol = "cont-8.2", Implementation = "OpenScofo C++";
    fs::path History = Root / "follower_validation.json", Directory = Root / "mirex_results";
};

Options Parse(int argc, char **argv) {
    Options Opt;
    std::optional<double> Override;
    for (int i = 1; i < argc; ++i) {
        std::string Arg = argv[i];
        auto Value = [&]() -> std::string {
            if (++i == argc)
                throw std::runtime_error("Missing value for " + Arg);
            return argv[i];
        };
        if (Arg == "--diagnostic")
            Opt.Diagnostic = true;
        else if (Arg == "--generate-annotations")
            Opt.GenerateAnnotations = true;
        else if (Arg == "--piece")
            Opt.Recording = Value();
        else if (Arg == "--protocol")
            Opt.Protocol = Value();
        else if (Arg == "--implementation-name")
            Opt.Implementation = Value();
        else if (Arg == "--results-path")
            Opt.History = Value();
        else if (Arg == "--result-files-dir")
            Opt.Directory = Value();
        else if (Arg == "--write-result-files")
            Opt.WriteFiles = true;
        else if (Arg == "--no-mirex-strict")
            Opt.Strict = false;
        else if (Arg == "--mirex-strict")
            Opt.Strict = true;
        else if (Arg == "--tolerance-ms") {
            auto Text = Value();
            size_t End;
            Override = std::stod(Text, &End);
            if (End != Text.size() || !std::isfinite(*Override) || *Override < 0)
                throw std::runtime_error("Invalid tolerance");
        } else
            throw std::runtime_error("Unknown argument: " + Arg);
    }
    if (Opt.Protocol != "cont-8.2" && Opt.Protocol != "mirex-2006")
        throw std::runtime_error("Unknown protocol");
    if (!Opt.Strict)
        Opt.Tolerance = Override.value_or(Opt.Protocol == "cont-8.2" ? 250 : 2000);
    return Opt;
}

std::vector<Piece> Discover(const Options &Opt) {
    std::vector<Piece> Pieces;
    auto Collect = [&](fs::path Dir, fs::path Scores, std::string Prefix, bool Synthetic) {
        if (!fs::is_directory(Dir))
            return;
        std::vector<fs::path> Paths;
        for (const auto &Entry : fs::directory_iterator(Dir)) {
            auto Path = Entry.path();
            if (!Opt.Recording.empty() && Path.filename() != Opt.Recording)
                continue;
            auto Stem = Path.stem().string();
            if (!Stem.starts_with(Prefix) || !Entry.is_regular_file())
                continue;
            if (Synthetic ? Path.extension() != ".wav" : (Path.extension() != ".mp3" && Path.extension() != ".wav"))
                continue;
            Paths.push_back(Path);
        }
        std::sort(Paths.begin(), Paths.end(), [](const auto &A, const auto &B) {
            auto Key = [](const fs::path &Path) {
                auto Stem = Path.stem().string();
                auto Start = Stem.find_last_not_of("0123456789") + 1;
                return std::tuple(Stem.substr(0, Start), Stem.size(), Path);
            };
            return Key(A) < Key(B);
        });

        for (auto &Path : Paths) {
            auto Stem = Path.stem().string();
            auto Score = Scores / (Stem + ".scofo");
            auto Annotation = Scores / (Stem + ".json");
            if (Synthetic && (Opt.GenerateAnnotations || !fs::exists(Annotation)))
                Annotation.clear();
            if (!fs::exists(Score) || (!Synthetic && !fs::exists(Annotation)))
                continue;
            if (Synthetic && fs::file_size(Path) <= 44) {
                std::cerr << "Skipping empty WAV " << Path.filename() << '\n';
                continue;
            }
            Pieces.push_back({Path.filename().string(), Annotation, Score, Dir, 0, {}, {}});
        }
    };

    if (!Opt.GenerateAnnotations) {
        auto Mini = Root.parent_path() / "04-miniaturas";
        Collect(Mini / "Audios", Mini / "Extras", "miniatura", false);
        Collect(Root / "real", Root / "real", "", false);
    }
    Collect(Root / "audios", Root / "audios", "score-", true);
    if (Pieces.empty())
        throw std::runtime_error("No benchmark recordings with matching scores found");
    return Pieces;
}

struct Metrics {
    size_t Count = 0, False = 0;
    std::vector<double> Offsets;
    double Precision() const {
        return double(Offsets.size()) / Count;
    }
    double Mean = 0, Absolute = 0, Std = 0;
    void Calculate() {
        if (Offsets.empty())
            return;
        for (double Offset : Offsets) {
            Mean += Offset;
            Absolute += std::abs(Offset);
        }
        Mean /= Offsets.size();
        Absolute /= Offsets.size();
        for (double Offset : Offsets)
            Std += (Offset - Mean) * (Offset - Mean);
        Std = std::sqrt(Std / Offsets.size());
    }
};

struct ResultsTable {
    int NameWidth = 15;

    void Row(const std::string &Name, auto Matched, auto Reference, auto Percent, auto Missed, auto FP, auto Absolute,
             auto Mean, auto Std) const {
        std::cout << std::left << std::setw(NameWidth) << Name << std::right << std::fixed << std::setprecision(2)
                  << std::setw(9) << Matched << std::setw(7) << Reference << std::setw(9) << Percent << std::setw(8)
                  << Missed << std::setw(6) << FP << std::setw(12) << Absolute << std::setw(12) << Mean << std::setw(11)
                  << Std << '\n';
    }

    void Print(const std::string &Name, const Metrics &M) const {
        Row(Name, M.Offsets.size(), M.Count, M.Precision() * 100, M.Count - M.Offsets.size(), M.False, M.Absolute,
            M.Mean, M.Std);
    }
};

struct Run {
    ResultsTable Table;
    Metrics Total;
    double PrecisionSum = 0;
    Json Entries = Json::array(), Files = Json::array();
    std::map<std::string, int> Misses;
};

std::map<int, double> ScoreOnsets(const OpenScofo::States &States) {
    std::map<int, double> Onsets;
    for (const auto &State : States)
        if (State.ScorePos > 0)
            Onsets.emplace(State.ScorePos, State.OnsetExpected);

    return Onsets;
}

void CheckSyntheticRecording(const Piece &P, const std::map<int, double> &Onsets) {
    if (!std::equal(Onsets.begin(), Onsets.end(), P.Expected.begin(), P.Expected.end(),
                    [](const auto &A, const auto &B) {
                        return A.first == B.first && std::abs(A.second - B.second) <= 1e-6;
                    }))
        throw std::runtime_error("Annotations disagree with " + P.ScorePath.filename().string() +
                                 ". Check the WAV/score pair and rerun --generate-annotations");

    const double Duration = static_cast<double>(P.Samples.size()) / P.SampleRate;
    if (Onsets.rbegin()->second >= Duration)
        throw std::runtime_error("Recording ends before the last score event in " + P.Name);
    size_t Silent = 0;
    for (auto It = Onsets.begin(); It != Onsets.end(); ++It) {
        const auto Next = std::next(It);
        const double End = Next == Onsets.end() ? Duration : Next->second;
        // Ignore the previous sample's 40 ms release in render.pd.
        const auto Start = std::lround((It->second + 0.05) * P.SampleRate);
        const auto Stop = std::lround(End * P.SampleRate);
        if (Start >= 0 && Start < Stop && static_cast<size_t>(Stop) <= P.Samples.size() &&
            std::all_of(P.Samples.begin() + Start, P.Samples.begin() + Stop, [](float X) { return X == 0; }))
            ++Silent;
    }
    if (Silent)
        std::cerr << "Warning: " << P.Name << " has " << Silent << " silent event intervals out of "
                  << Onsets.size() << ". Check the offline render.\n";
}

void Evaluate(Piece P, const Options &Opt, Run &Results) {
    auto Audio = P.AudioDirectory / P.Name;
    if (P.JsonPath.empty())
        LoadWav(P, Audio);
    else
        LoadPiece(P, Audio);
    if (P.SampleRate != SampleRate)
        throw std::runtime_error("Expected 48000 Hz for " + P.Name);
    OpenScofo::OpenScofo Follower(SampleRate, 2048, 256);
    Follower.SetLogLevel(spdlog::level::warn);
    if (!Follower.LoadScore(P.ScorePath.string()))
        throw std::runtime_error("Cannot load " + P.ScorePath.string());
    Follower.SetCurrentEvent(0);

    const bool Trace =
        Opt.Diagnostic && (P.Name == "score-15.wav" || P.Name == "score-30.wav" || P.Name == "score-32.wav");
    Json Diagnostics, Transitions = Json::array();
    std::map<int, std::vector<int>> Candidates;
    std::map<int, std::string> Types;
    constexpr std::array Names{"FIRSTEVENT", "REST", "NOTE", "CHORD", "TRILL", "GLISS", "PTECH", "UTECH", "EVENT"};
    for (auto &State : Follower.GetStates()) {
        int Pos = State.ScorePos;
        auto Type = Names.at(State.Type);
        if (Pos > 0)
            Types.emplace(Pos, Type);
        if (Trace) {
            Candidates[Pos].push_back(State.Index);
            Diagnostics["state_map"].push_back({{"index", State.Index},
                                                {"score_pos", Pos},
                                                {"type", Type},
                                                {"onset_expected_s", State.OnsetExpected},
                                                {"duration_beats", State.Duration},
                                                {"score_line", State.Type == OpenScofo::FIRSTEVENT ? 0 : State.Line}});
        }
    }
    if (P.AudioDirectory == Root / "audios") {
        auto Onsets = ScoreOnsets(Follower.GetStates());
        if (Onsets.empty())
            throw std::runtime_error("No score events for " + P.Name);
        if (P.JsonPath.empty())
            P.Expected = Onsets;
        CheckSyntheticRecording(P, Onsets);
    }

    std::ofstream Output;
    if (Opt.WriteFiles) {
        fs::create_directories(Opt.Directory);
        Output.exceptions(std::ios::badbit | std::ios::failbit);
        Output.open(Opt.Directory / (Audio.stem().string() + ".result.txt"));
        Output << std::fixed << std::setprecision(3);
    }
    std::map<int, double> Detected;
    std::array<float, 64> Block;
    int Prev = 0, Index = Follower.GetCurrentStateIndex();
    std::optional<size_t> Anomaly;
    for (size_t Start = 0; Start < P.Samples.size(); Start += Block.size()) {
        Block.fill(0);
        std::copy_n(P.Samples.data() + Start, std::min(Block.size(), P.Samples.size() - Start), Block.data());
        if (!Follower.ProcessBlock(Block.data(), Block.size()))
            throw std::runtime_error("Processing failed for " + P.Name);
        int Pos = Follower.GetCurrentScorePosition();
        if (Pos <= 0)
            continue;
        int Next = Trace ? Follower.GetCurrentStateIndex() : Index;
        if (Prev == Pos && Next == Index)
            continue;
        double Time = double(Start) / SampleRate;
        auto Ref = P.Expected.find(Pos);
        bool Known = Ref != P.Expected.end();
        double Expected = Known ? Ref->second : -1;
        double Offset = (Time - Expected) * 1000;
        if (Prev != Pos) {
            Detected.emplace(Pos, Time);
            if (Opt.WriteFiles)
                Output << Time * 1000 << " " << Time * 1000 << " " << Expected * 1000 << " " << Pos << "\n";
            if (Trace)
                Diagnostics["detected_events"].push_back({Pos, Time});
        }
        if (Trace) {
            std::vector<int> Skipped;
            for (int i = Prev + 1; i < Pos; ++i)
                Skipped.push_back(i);
            if (!Anomaly && (!Skipped.empty() || (Prev != Pos && Known && std::abs(Offset) > Opt.Tolerance)))
                Anomaly = Transitions.size();
            Transitions.push_back({{"time_s", Time},
                                   {"from_score_pos", Prev},
                                   {"to_score_pos", Pos},
                                   {"from_state_index", Index},
                                   {"to_state_index", Next},
                                   {"candidate_state_indices", Candidates[Pos]},
                                   {"kind", Prev == Pos ? "INTERNAL_STATE" : "SCORE_POSITION"},
                                   {"skipped_score_positions", Skipped},
                                   {"expected_time_s", Known ? Json(Expected) : Json(nullptr)},
                                   {"offset_ms", Known ? Json(Offset) : Json(nullptr)}});
        }
        Prev = Pos;
        Index = Next;
    }
    if (Opt.WriteFiles)
        Output.close();
    Metrics M;
    M.Count = P.Expected.size();
    std::vector<int> Missing, Misaligned, Unexpected;
    for (auto [Pos, Time] : P.Expected) {
        if (Trace)
            Diagnostics["expected_times_s"][std::to_string(Pos)] = Time;
        auto It = Detected.find(Pos);
        if (It != Detected.end()) {
            double Offset = (It->second - Time) * 1000;
            if (std::abs(Offset) <= Opt.Tolerance) {
                M.Offsets.push_back(Offset);
                continue;
            }
            Misaligned.push_back(Pos);
        }
        Missing.push_back(Pos);
        if (Opt.Diagnostic) {
            auto Current = Types.find(Pos);
            std::string Context = "UNKNOWN";
            if (Current != Types.end()) {
                Context = (Current == Types.begin() ? "START_OF_SCORE" : std::prev(Current)->second) + " -> " +
                          Current->second + " -> " +
                          (std::next(Current) == Types.end() ? "END_OF_SCORE" : std::next(Current)->second);
            }
            ++Results.Misses[Context + (It == Detected.end() ? " (not detected)" : " (misaligned)")];
        }
    }
    for (auto [Pos, Time] : Detected)
        if (!P.Expected.contains(Pos))
            Unexpected.push_back(Pos);
    M.False = Unexpected.size();
    M.Calculate();
    Results.Table.Print(P.Name, M);
    Results.Total.Count += M.Count;
    Results.Total.False += M.False;
    Results.Total.Offsets.insert(Results.Total.Offsets.end(), M.Offsets.begin(), M.Offsets.end());
    Results.PrecisionSum += M.Precision();
    if (!Opt.Diagnostic)
        return;

    Json Entry = {{"audio_file", Audio.lexically_relative(Root).generic_string()},
                  {"score_file", P.ScorePath.lexically_relative(Root).generic_string()},
                  {"annotations_file",
                   P.JsonPath.empty() ? Json(nullptr) : Json(P.JsonPath.lexically_relative(Root).generic_string())}};
    Results.Files.push_back(Entry);
    Entry["metrics"] = {{"reference_events", M.Count},
                        {"matched_events", M.Offsets.size()},
                        {"missed_notes", Missing.size()},
                        {"missed_notes_pct", 100.0 * Missing.size() / M.Count},
                        {"false_positives", M.False},
                        {"precision", M.Precision()},
                        {"precision_pct", M.Precision() * 100},
                        {"mean_abs_offset_ms", M.Absolute},
                        {"mean_offset_ms", M.Mean},
                        {"std_offset_ms", M.Std},
                        {"latency_ms_mean", 0},
                        {"protocol", Opt.Protocol},
                        {"tolerance_ms", Opt.Tolerance},
                        {"missing_positions", Missing},
                        {"misaligned_positions", Misaligned},
                        {"unexpected_positions", Unexpected},
                        {"false_positive_positions", Unexpected},
                        {"matched_offsets_ms", M.Offsets}};
    if (Trace) {
        Diagnostics["internal_state_index_available"] = true;
        Diagnostics["first_anomaly_transition_index"] = Anomaly ? Json(*Anomaly) : Json(nullptr);
        auto &Context = Diagnostics["first_anomaly_context"] = Json::array();
        if (Anomaly)
            for (size_t i = *Anomaly > 4 ? *Anomaly - 4 : 0; i < std::min(Transitions.size(), *Anomaly + 5); ++i)
                Context.push_back(Transitions[i]);
        Diagnostics["transitions"] = std::move(Transitions);
        Entry["diagnostics"] = std::move(Diagnostics);
    }
    Results.Entries.push_back(std::move(Entry));
}

void WriteJson(const fs::path &Path, const Json &Storage) {
    if (Path.has_parent_path())
        fs::create_directories(Path.parent_path());
    auto Temp = Path;
    Temp += ".tmp";
    std::ofstream Out;
    Out.exceptions(std::ios::badbit | std::ios::failbit);
    Out.open(Temp);
    Out << std::setw(2) << Storage << '\n';
    Out.close();
    fs::rename(Temp, Path);
    std::cout << "Saved " << Path << '\n';
}

void GenerateAnnotations(Piece P) {
    auto Audio = P.AudioDirectory / P.Name;
    LoadWav(P, Audio);
    if (P.SampleRate <= 0)
        throw std::runtime_error("Invalid sample rate for " + P.Name);
    const double Duration = static_cast<double>(P.Samples.size()) / P.SampleRate;

    // Parsing is sufficient for timing and does not initialize the inference model.
    OpenScofo::Score Score;
    P.Expected = ScoreOnsets(Score.Parse(P.ScorePath).second);
    if (!Score.ScoreIsLoaded() || P.Expected.empty())
        throw std::runtime_error("No score events in " + P.ScorePath.string());

    auto Seconds = [](double Time) { return std::round(Time * 1e6) / 1e6; };
    Json Events = Json::array();
    for (auto [Position, Onset] : P.Expected) {
        if (!std::isfinite(Onset) || Onset < 0 || Onset >= Duration)
            throw std::runtime_error("Invalid onset for event " + std::to_string(Position) + " in " + P.Name);
        Events.push_back({{"event", Position}, {"timestamp_seconds", Seconds(Onset)}});
    }
    WriteJson(Audio.replace_extension(".json"),
              {{"audio", P.Name}, {"duration_seconds", Seconds(Duration)}, {"events", std::move(Events)}});
}

void Save(Run &Results, const Options &Opt) {
    Json Storage = Json::object();
    if (fs::exists(Opt.History)) {
        std::ifstream Input(Opt.History);
        Input >> Storage;
    }
    auto Now = std::time(nullptr);
    std::ostringstream Stamp;
    Stamp << std::put_time(std::localtime(&Now), "%Y-%m-%dT%H:%M:%S");
    Json Metadata = {{"timestamp", Stamp.str()},
                     {"schema_version", "mirex_2006_v2"},
                     {"implementation", Opt.Implementation},
                     {"protocol", Opt.Protocol},
                     {"tolerance_ms", Opt.Tolerance}};
    auto &M = Results.Total;
    auto N = Results.Files.size();
    double Piecewise = Results.PrecisionSum / N;
    std::cout << "Piecewise precision " << 100 * Piecewise << "%\n";
    auto &Runs = Storage["run_history"];
    const Json *Best = nullptr;
    for (auto &Previous : Runs) {
        if (Previous.at("protocol") != Opt.Protocol || Previous.at("tolerance_ms") != Opt.Tolerance ||
            Previous.at("files_processed") != N || Previous.at("schema_version") != Metadata["schema_version"])
            continue;
        auto &Stats = Previous.at("global_metrics");
        if (!Best || Stats.at("overall_precision") > Best->at("global_metrics").at("overall_precision"))
            Best = &Previous;
    }
    if (Best) {
        auto &Stats = Best->at("global_metrics");
        std::cout << "Previous best for this protocol, tolerance and file count: " << Best->at("implementation") << " "
                  << Stats.at("overall_precision_pct") << "%, change "
                  << M.Precision() * 100 - Stats.at("overall_precision_pct").get<double>() << " percentage points\n";
    }
    for (auto &Entry : Results.Entries) {
        Entry.update(Metadata);
        Storage["history"].push_back(std::move(Entry));
    }
    auto Summary = Metadata;
    Summary["files_processed"] = N;
    Summary["pieces"] = std::move(Results.Files);
    Summary["global_metrics"] = {{"files_processed", N},
                                 {"total_reference_events", M.Count},
                                 {"total_missed_notes", M.Count - M.Offsets.size()},
                                 {"total_false_positives", M.False},
                                 {"overall_precision", M.Precision()},
                                 {"overall_precision_pct", M.Precision() * 100},
                                 {"piecewise_precision", Piecewise},
                                 {"piecewise_precision_pct", Piecewise * 100},
                                 {"global_mean_abs_offset_ms", M.Absolute},
                                 {"piecewise_mean_abs_offset_ms", M.Absolute},
                                 {"global_mean_offset_ms", M.Mean},
                                 {"global_std_offset_ms", M.Std},
                                 {"average_latency_ms", 0}};
    Runs.push_back(std::move(Summary));
    Storage["schema_version"] = Metadata["schema_version"];
    Storage["last_updated"] = Stamp.str();
    WriteJson(Opt.History, Storage);
}

int main(int argc, char **argv) try {
    if (argc == 2 && std::string(argv[1]) == "--help") {
        std::cout << "follower_benchmark [--piece FILENAME] [--diagnostic] [--results-path FILE] "
                     "[--implementation-name LABEL]\n"
                     "  [--write-result-files] [--result-files-dir DIR] [--protocol cont-8.2|mirex-2006]\n"
                     "  [--mirex-strict | --no-mirex-strict [--tolerance-ms MS]]\n"
                     "follower_benchmark --generate-annotations [--piece score-1.wav]\n"
                     "Strict mode uses 250 ms. Only --diagnostic writes JSON history.\n";
        return 0;
    }
    auto Opt = Parse(argc, argv);
    auto Pieces = Discover(Opt);
    if (Opt.GenerateAnnotations) {
        for (auto &P : Pieces)
            GenerateAnnotations(std::move(P));
        return 0;
    }
    Run Results;
    std::cout << Opt.Protocol << ", tolerance " << Opt.Tolerance << " ms\n";
    for (const auto &P : Pieces)
        Results.Table.NameWidth = std::max(Results.Table.NameWidth, static_cast<int>(P.Name.size()));
    Results.Table.Row("Recording", "Matched", "Ref", "Match %", "Missed", "FP", "|Off| (ms)", "Mean (ms)", "Std (ms)");
    for (auto &P : Pieces)
        Evaluate(std::move(P), Opt, Results);
    Results.Total.Calculate();
    Results.Table.Print("TOTAL", Results.Total);
    if (Opt.Diagnostic) {
        for (auto &[Context, Count] : Results.Misses)
            std::cout << std::setw(5) << Count << " missed: " << Context << '\n';
        Save(Results, Opt);
    }
    return 0;
} catch (const std::exception &Error) {
    std::cerr << "Benchmark failed: " << Error.what() << '\n';
    return 1;
}
