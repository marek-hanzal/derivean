#include "procedural-audio/fn/WriteWaveformAudioFile.hpp"

#include "procedural-audio/constant/ProceduralAudioConstants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <limits>
#include <system_error>

namespace derivean::engine::proceduralAudio {
namespace {

void writeLittleEndianUnsigned16(std::ofstream& stream, std::uint16_t value) {
    const auto widenedValue = static_cast<std::uint32_t>(value);
    const std::array<char, 2U> bytes{
        static_cast<char>(widenedValue & 0xFFU),
        static_cast<char>((widenedValue >> 8U) & 0xFFU),
    };
    stream.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
}

void writeLittleEndianUnsigned32(std::ofstream& stream, std::uint32_t value) {
    const std::array<char, 4U> bytes{
        static_cast<char>(value & 0xFFU),
        static_cast<char>((value >> 8U) & 0xFFU),
        static_cast<char>((value >> 16U) & 0xFFU),
        static_cast<char>((value >> 24U) & 0xFFU),
    };
    stream.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
}

void writeLittleEndianSigned16(std::ofstream& stream, std::int16_t value) {
    writeLittleEndianUnsigned16(stream, static_cast<std::uint16_t>(value));
}

} // namespace

std::expected<void, std::string> writeStereoWaveformAudioFile(const std::filesystem::path& outputPath,
                                                              std::span<const float> interleavedStereoSamples,
                                                              std::uint32_t sampleRateHertz) {
    if (sampleRateHertz < minimumAudioSampleRateHertz || sampleRateHertz > maximumAudioSampleRateHertz) {
        return std::unexpected("Sample rate outside supported range [16000, 96000] Hz.");
    }
    if (interleavedStereoSamples.empty() || (interleavedStereoSamples.size() % audioStereoChannelCount) != 0U) {
        return std::unexpected("Interleaved stereo buffer must contain a nonzero even number of samples.");
    }
    const std::uint64_t dataByteSizeWide =
        static_cast<std::uint64_t>(interleavedStereoSamples.size()) * sizeof(std::int16_t);
    if (dataByteSizeWide > static_cast<std::uint64_t>(std::numeric_limits<std::uint32_t>::max()) - 36U) {
        return std::unexpected("Waveform audio data exceeds RIFF 32-bit chunk limit.");
    }

    std::error_code directoryError;
    if (outputPath.has_parent_path()) {
        std::filesystem::create_directories(outputPath.parent_path(), directoryError);
        if (directoryError) {
            return std::unexpected("Failed creating output directory: " + directoryError.message());
        }
    }

    std::ofstream outputStream(outputPath, std::ios::binary | std::ios::trunc);
    if (!outputStream) {
        return std::unexpected("Failed opening waveform output file: " + outputPath.string());
    }

    const auto dataByteSize = static_cast<std::uint32_t>(dataByteSizeWide);
    const std::uint32_t containerChunkSize = 36U + dataByteSize;
    constexpr std::uint16_t linearPulseCodeModulationFormatCode = 1U;
    constexpr std::uint16_t channelCount = 2U;
    constexpr std::uint16_t bitsPerSample = 16U;
    constexpr std::uint16_t blockAlignBytes = channelCount * (bitsPerSample / 8U);
    const std::uint32_t byteRate = sampleRateHertz * static_cast<std::uint32_t>(blockAlignBytes);

    outputStream.write("RIFF", 4);
    writeLittleEndianUnsigned32(outputStream, containerChunkSize);
    outputStream.write("WAVE", 4);
    outputStream.write("fmt ", 4);
    writeLittleEndianUnsigned32(outputStream, 16U);
    writeLittleEndianUnsigned16(outputStream, linearPulseCodeModulationFormatCode);
    writeLittleEndianUnsigned16(outputStream, channelCount);
    writeLittleEndianUnsigned32(outputStream, sampleRateHertz);
    writeLittleEndianUnsigned32(outputStream, byteRate);
    writeLittleEndianUnsigned16(outputStream, blockAlignBytes);
    writeLittleEndianUnsigned16(outputStream, bitsPerSample);
    outputStream.write("data", 4);
    writeLittleEndianUnsigned32(outputStream, dataByteSize);

    for (const float rawSample : interleavedStereoSamples) {
        const float finiteSample = std::isfinite(rawSample) ? std::clamp(rawSample, -1.0f, 1.0f) : 0.0f;
        const auto quantizedSample = static_cast<std::int16_t>(std::lrint(finiteSample * 32767.0f));
        writeLittleEndianSigned16(outputStream, quantizedSample);
    }

    outputStream.flush();
    if (!outputStream.good()) {
        return std::unexpected("Failed flushing waveform output file: " + outputPath.string());
    }
    return {};
}

} // namespace derivean::engine::proceduralAudio
