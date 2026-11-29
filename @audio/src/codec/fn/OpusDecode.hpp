#pragma once

#include "codec/type/AudioClip.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>

namespace derivean::audio {

// Decodes an in-memory Ogg Opus bitstream (48 kHz native) via libopusfile (Xiph.Org, BSD-3-Clause).
std::optional<AudioClip> decodeOpusMemory(const uint8_t* data, size_t size);

// Loads all embedded CC0 Opus clips into RAM as compact 48 kHz int16 PCM.
bool loadEmbeddedSampleBank(SampleBank& bank);

} // namespace derivean::audio
