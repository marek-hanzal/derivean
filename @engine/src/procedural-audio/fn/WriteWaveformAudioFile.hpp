#pragma once

#include <cstdint>
#include <expected>
#include <filesystem>
#include <span>
#include <string>

namespace derivean::engine::proceduralAudio {

// Exports interleaved stereo floating-point samples in [-1, 1] as a standard 16-bit linear PCM RIFF/WAVE file
// for offline spectral verification and human listening acceptance (#721).
[[nodiscard]] std::expected<void, std::string> writeStereoWaveformAudioFile(
    const std::filesystem::path& outputPath, std::span<const float> interleavedStereoSamples,
    std::uint32_t sampleRateHertz);

} // namespace derivean::engine::proceduralAudio
