#pragma once

#include "game/type/Frame.hpp"
#include "scene/type/AcousticState.hpp"

#include <cstdint>
#include <vector>

namespace derivean::audio {

// Pure interpreter converting live simulation Frame telemetry into physical acoustic layer targets.
AcousticSnapshot interpretFrame(const derivean::Frame& frame, const ListenerPose& listener,
                                float masterVolume, bool muted, bool paused) noexcept;

// Generates delayed multi-segment 3D "traveling" thunder wave arrivals along an authoritative
// @engine LightningBolt (base -> top with deterministic lateral tortuosity), using speed of sound
// c(T, humidity) and exact ISO 9613-1 atmospheric low-pass attenuation per channel segment.
// See docs/credits/audio.md (Few 1969; Ribner & Roy 1982; Blanco et al. 2009; Reiss et al. 2021).
void enqueuePhysicalThunder(std::vector<PendingThunder>& queue,
                            const derivean::LightningBolt& bolt,
                            const Position& listenerEye,
                            double tempC,
                            double humidity01,
                            double pressurePa,
                            uint32_t& rngState);

} // namespace derivean::audio
