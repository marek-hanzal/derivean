#pragma once

#include "game/type/Frame.hpp"

#include <SDL3/SDL.h>
#include <glm/glm.hpp>

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::render {

// Mirrors CloudSky in CloudDensity.slang (exact 1:1 layout with density.ts).
struct alignas(16) CloudSkyGpu {
    glm::vec4 grid{};     // xy: renderOrigin on weather grid in repeats, z: 1/span, w: cells
    glm::vec4 steerDatum{}; // xy: renderOrigin in BroadRepeat, z: datum (renderOrigin.y), w: unused
    glm::vec4 range[3]{}; // per band: x = low m, y = high m, z = active [0/1], w = band0 maxPrecip
    glm::vec4 drift[3]{}; // per band: xy plain repeats, zw streaked repeats
    glm::vec4 wind01{};   // xy: band 0 unit wind, zw: band 1 unit wind
    glm::vec4 wind2Pad{}; // xy: band 2 unit wind, zw: unused
};

struct CloudOverhead {
    float cover{};
    float opticalDepth{};
};

// Owns the 6-layer RGBA32F weather band texture, smooth snapshot blending, wind drift integration, and band ranges.
class CloudFieldState {
public:
    bool init(SDL_GPUDevice* device);
    void reset();
    void destroy(SDL_GPUDevice* device);

    // Ingests new CloudProjection snapshots and tracks calendar drift.
    void apply(const derivean::Frame& frame, double nowMs);

    // Uploads blended bands/snow textures into `copy` when due and fills `outSky` + `outOverhead`. Returns true when any band has clouds.
    bool update(SDL_GPUDevice* device, SDL_GPUCopyPass* copy,
                const std::array<double, 3>& renderOrigin,
                const std::array<double, 3>& worldEye, double nowMs,
                CloudSkyGpu& outSky, CloudOverhead& outOverhead);

    [[nodiscard]] SDL_GPUTexture* bandsTexture() const noexcept { return bandsTex_; }
    [[nodiscard]] SDL_GPUTexture* snowTexture() const noexcept { return snowTex_; }
    [[nodiscard]] bool hasField() const noexcept { return hasField_; }
    [[nodiscard]] double lastCloudMoveMeters() const noexcept { return lastMoveMeters_; }

    // Populates per-cell altitude snowline grid coordinates for Cube.frag.slang.
    void fillSnowUniforms(const std::array<double, 3>& renderOrigin, double seaLevel,
                          glm::vec4& outPlace, glm::vec4& outGrid) const noexcept;

    // Evaluates physical 3-band slant cloud transmittance along unit ENU ray `dir` from `worldEye` (0 = opaque, 1 = clear).
    [[nodiscard]] float slantTransmittance(const std::array<double, 3>& worldEye,
                                           const glm::vec3& dir, float fallbackCover) const noexcept;

private:
    bool uploadBands(SDL_GPUDevice* device, SDL_GPUCopyPass* copy, const float* rgba32f, int size);
    bool uploadSnow(SDL_GPUDevice* device, SDL_GPUCopyPass* copy, const float* rgba32f, int size);

    SDL_GPUTexture* bandsTex_{};
    SDL_GPUTexture* snowTex_{};
    SDL_GPUTransferBuffer* bandsStaging_{};
    SDL_GPUTransferBuffer* snowStaging_{};
    uint32_t bandsStagingCap_{};
    uint32_t snowStagingCap_{};
    int texSize_{};
    int snowTexSize_{};

    bool hasField_{};
    bool hasSnow_{};
    bool hasAshGround_{};
    int size_{};
    double cell_{12000.0};
    double span_{192000.0};
    std::array<double, 2> origin_{0.0, 0.0};

    std::vector<float> fromLayers_;
    std::vector<float> toLayers_;
    std::vector<float> shownLayers_;
    std::vector<float> fromSnowLayers_;
    std::vector<float> toSnowLayers_;
    std::vector<float> shownSnowLayers_;
    std::vector<float> fromDepth_;
    std::vector<float> toDepth_;
    std::vector<float> shownDepth_;
    bool dirtySnowUpload_{false};
    std::array<std::vector<float>, 3> windX_{};
    std::array<std::vector<float>, 3> windZ_{};

    double arrivedMs_{0.0};
    double blendDurationMs_{2000.0};
    double lastUploadMs_{-1e9};
    float share_{1.0f};
    bool dirtyUpload_{false};

    bool hasCalendar_{false};
    double lastCalendarSec_{0.0};
    double movedSec_{0.0};
    double lastMoveMeters_{0.0};
    double lastUpdateMs_{-1e9};
    bool hasPrevOrigin_{false};
    std::array<double, 2> prevRenderOrigin_{0.0, 0.0};
    std::array<std::array<double, 2>, 3> drifts_{};
    std::array<std::array<double, 2>, 3> streakPhase_{};
    std::array<double, 3> headings_{0.0, 0.0, 0.0};
    std::array<bool, 3> hasHeadings_{false, false, false};
};

} // namespace derivean::render
