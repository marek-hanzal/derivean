#include "codec/fn/OpusDecode.hpp"

#include "resource/fn/AudioResources.hpp"

#include <opus/opusfile.h>

#include <cstdio>

namespace derivean::audio {

std::optional<AudioClip> decodeOpusMemory(const uint8_t* data, size_t size) {
    if (!data || size == 0) return std::nullopt;

    int err = 0;
    OggOpusFile* of = op_open_memory(data, size, &err);
    if (!of || err != 0) {
        if (of) op_free(of);
        return std::nullopt;
    }

    const int rawChannels = op_channel_count(of, -1);
    if (rawChannels <= 0) {
        op_free(of);
        return std::nullopt;
    }
    const uint32_t channels = (rawChannels >= 2) ? 2u : 1u;
    const ogg_int64_t totalPcm = op_pcm_total(of, -1);

    AudioClip clip{};
    clip.sampleRate = AudioSampleRate;
    clip.channels = channels;
    if (totalPcm > 0) {
        clip.samples.reserve(static_cast<size_t>(totalPcm) * channels);
    }

    // Read in 4096-sample chunks; op_read returns per-channel samples decoded.
    std::array<opus_int16, 4096 * 2> chunk{};
    for (;;) {
        int link = 0;
        const int frames = (channels == 2)
            ? op_read_stereo(of, chunk.data(), static_cast<int>(chunk.size()))
            : op_read(of, chunk.data(), static_cast<int>(chunk.size()), &link);
        if (frames == 0) break;
        if (frames < 0) {
            if (frames == OP_HOLE) continue;
            op_free(of);
            return std::nullopt;
        }
        if (channels == 1) {
            const int linkCh = op_channel_count(of, link);
            if (linkCh <= 0) {
                op_free(of);
                return std::nullopt;
            }
            if (linkCh == 1) {
                clip.samples.insert(clip.samples.end(), chunk.begin(), chunk.begin() + static_cast<std::ptrdiff_t>(frames));
            } else {
                // Downmix unexpected multi-channel chained link cleanly to mono.
                for (int f = 0; f < frames; ++f) {
                    int32_t sum = 0;
                    for (int c = 0; c < linkCh; ++c) sum += chunk[static_cast<size_t>(f * linkCh + c)];
                    clip.samples.push_back(static_cast<int16_t>(sum / linkCh));
                }
            }
        } else {
            const size_t count = static_cast<size_t>(frames) * 2u;
            clip.samples.insert(clip.samples.end(), chunk.begin(), chunk.begin() + static_cast<std::ptrdiff_t>(count));
        }
    }

    op_free(of);
    if (clip.empty()) return std::nullopt;
    return clip;
}

bool loadEmbeddedSampleBank(SampleBank& bank) {
    bank.loadedCount = 0;
    for (size_t i = 0; i < SoundCount; ++i) {
        const AudioResourceView view = getAudioResource(SoundResourceKeys[i]);
        if (view.empty()) {
            std::fprintf(stderr, "[audio] Missing embedded resource: %.*s\n",
                         int(SoundResourceKeys[i].size()), SoundResourceKeys[i].data());
            continue;
        }
        auto decoded = decodeOpusMemory(view.data, view.size);
        if (!decoded) {
            std::fprintf(stderr, "[audio] Failed to decode Opus resource: %.*s\n",
                         int(SoundResourceKeys[i].size()), SoundResourceKeys[i].data());
            continue;
        }
        bank.clips[i] = std::move(*decoded);
        ++bank.loadedCount;
    }
    return bank.loadedCount == SoundCount;
}

} // namespace derivean::audio
