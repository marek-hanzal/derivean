// Cohesive 6-layer WMO cloud weather + 12-rung altitude snowline encoder, seamless cell-shifted blender & wind-drift state (549 lines).
#include "clouds/fn/CloudFieldState.hpp"
#include "gpu/type/GpuContext.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>

namespace derivean::render {
namespace {

constexpr int kBands = 3;
constexpr int kBandLayers = 2;
constexpr int kTotalLayers = kBands * kBandLayers;
constexpr int kSnowLayers = 4; // 12 snow rungs, snow line in layer 3.x, ash mass in layer 3.y
constexpr int kSnowRungs = 12;
constexpr int kReach = 8;
constexpr double kBlendUploadMs = 16.0;
constexpr double kLongestGust = 600.0;
constexpr double kBroadRepeat = 120000.0;
constexpr std::array<double, 3> kSmallRepeats = {7200.0, 5400.0, 3600.0};
constexpr double kStreakStretch = 2.3;
constexpr float kFillShare = 0.45f;
constexpr float kDensestCloud = 0.03f;
constexpr float kThinnestCover = 0.08f;

struct CloudFormSpec {
    float billow;
    float breadth;
    float streak;
};

// Matches CloudForms in @game/src/clouds/constant/forms.ts in derivean::planet::Genus order.
constexpr std::array<CloudFormSpec, 10> kCloudForms = {{
    {1.00f, 0.00f, 0.00f}, // Cumulus
    {1.00f, 1.00f, 0.00f}, // Cumulonimbus
    {0.00f, 1.00f, 0.00f}, // Stratus
    {0.55f, 0.30f, 0.00f}, // Stratocumulus
    {0.00f, 1.00f, 0.00f}, // Nimbostratus
    {0.60f, 0.00f, 0.00f}, // Altocumulus
    {0.00f, 1.00f, 0.00f}, // Altostratus
    {0.15f, 0.60f, 1.00f}, // Cirrus
    {0.60f, 0.00f, 0.00f}, // Cirrocumulus
    {0.00f, 1.00f, 0.35f}, // Cirrostratus
}};

double fract(double v) { return v - std::floor(v); }

void remapShiftedGrid(const std::vector<float>& src, const std::vector<float>& fallback,
                      int size, int layers, int floatsPerCell, int sx, int sz,
                      std::vector<float>& dst) {
    dst.resize(fallback.size());
    const size_t cells = size_t(size) * size_t(size);
    const size_t stride = size_t(floatsPerCell);
    for (int layer = 0; layer < layers; ++layer) {
        const size_t layerOff = size_t(layer) * cells * stride;
        for (int nz = 0; nz < size; ++nz) {
            const int oz = nz + sz;
            for (int nx = 0; nx < size; ++nx) {
                const int ox = nx + sx;
                const size_t dstIdx = layerOff + (size_t(nz) * size_t(size) + size_t(nx)) * stride;
                if (ox >= 0 && ox < size && oz >= 0 && oz < size) {
                    const size_t srcIdx = layerOff + (size_t(oz) * size_t(size) + size_t(ox)) * stride;
                    std::memcpy(&dst[dstIdx], &src[srcIdx], stride * sizeof(float));
                } else {
                    std::memcpy(&dst[dstIdx], &fallback[dstIdx], stride * sizeof(float));
                }
            }
        }
    }
}

float sampleGridBilinear(const float* data, int size, int stride, int channel, double fx, double fz) {
    const double gx = std::clamp(fx - 0.5, 0.0, double(size - 1));
    const double gz = std::clamp(fz - 0.5, 0.0, double(size - 1));
    const int x0 = int(std::floor(gx));
    const int z0 = int(std::floor(gz));
    const int x1 = std::min(x0 + 1, size - 1);
    const int z1 = std::min(z0 + 1, size - 1);
    const float tx = float(gx - double(x0));
    const float tz = float(gz - double(z0));
    const auto at = [&](int x, int z) {
        return data[(size_t(z) * size_t(size) + size_t(x)) * size_t(stride) + size_t(channel)];
    };
    const float a = at(x0, z0) + (at(x1, z0) - at(x0, z0)) * tx;
    const float b = at(x0, z1) + (at(x1, z1) - at(x0, z1)) * tx;
    return a + (b - a) * tz;
}

void encodeCloudLayers(const derivean::weather::CloudField& cf, std::vector<float>& out) {
    const int n = cf.size;
    const size_t cells = size_t(n) * size_t(n);
    out.assign(cells * 4u * size_t(kTotalLayers), 0.0f);

    for (int band = 0; band < kBands; ++band) {
        const auto& src = cf.band[size_t(band)];
        const size_t shapeOff = size_t(band * kBandLayers) * cells * 4u;
        const size_t formOff = shapeOff + cells * 4u;
        for (size_t i = 0; i < cells; ++i) {
            const float cover = (i < src.cover.size()) ? std::clamp(src.cover[i], 0.0f, 1.0f) : 0.0f;
            const float base = (i < src.base.size()) ? src.base[i] : 1200.0f;
            const float top = (i < src.top.size()) ? src.top[i] : (base + 500.0f);
            const float thickness = std::max(top - base, 30.0f);
            const float optDepth = (i < src.opticalDepth.size()) ? src.opticalDepth[i] : 0.0f;
            const float within = optDepth / std::max(cover, kThinnestCover);
            const float ice = (i < src.iceShare.size()) ? std::clamp(src.iceShare[i], 0.0f, 1.0f) : 0.0f;
            const uint8_t genus = (i < src.genus.size()) ? src.genus[i] : 0u;
            const CloudFormSpec spec = kCloudForms[genus < kCloudForms.size() ? genus : 0u];
            const float heaping = (i < cf.heaping.size()) ? std::clamp(cf.heaping[i], 0.0f, 1.0f) : 0.0f;

            out[shapeOff + i * 4 + 0] = cover;
            out[shapeOff + i * 4 + 1] = base;
            out[shapeOff + i * 4 + 2] = base + thickness;
            out[shapeOff + i * 4 + 3] = std::min(kDensestCloud, within / thickness / kFillShare);

            const float billow = (band == 0 && spec.billow >= 0.5f)
                ? std::max(0.5f, spec.billow * (0.55f + 0.45f * heaping))
                : spec.billow;
            const float rain = (i < cf.rain.size()) ? cf.rain[i] : 0.0f;
            const float snow = (i < cf.snow.size()) ? cf.snow[i] : 0.0f;
            const float precipMmH = (rain + snow) * 3600.0f;

            out[formOff + i * 4 + 0] = ice;
            out[formOff + i * 4 + 1] = billow;
            out[formOff + i * 4 + 2] = spec.breadth;
            out[formOff + i * 4 + 3] = (band == 0)
                ? std::min(1.0f, std::sqrt(std::max(0.0f, precipMmH) / 14.0f))
                : spec.streak * ice;
        }
    }
}

} // namespace

bool CloudFieldState::init(SDL_GPUDevice* device) {
    const std::array<float, 4 * kTotalLayers> zeros{};
    const std::array<float, 4 * kSnowLayers> snowZeros{};
    return uploadBands(device, nullptr, zeros.data(), 1) && uploadSnow(device, nullptr, snowZeros.data(), 1);
}

void CloudFieldState::reset() {
    hasField_ = false;
    hasSnow_ = false;
    hasAshGround_ = false;
    hasCalendar_ = false;
    movedSec_ = 0.0;
    lastMoveMeters_ = 0.0;
    lastUpdateMs_ = -1e9;
    hasPrevOrigin_ = false;
    prevRenderOrigin_ = {0.0, 0.0};
    drifts_ = {};
    streakPhase_ = {};
    headings_ = {0.0, 0.0, 0.0};
    hasHeadings_ = {false, false, false};
    share_ = 1.0f;
    dirtyUpload_ = false;
    dirtySnowUpload_ = false;
}

void CloudFieldState::destroy(SDL_GPUDevice* device) {
    if (device && bandsTex_) {
        SDL_ReleaseGPUTexture(device, bandsTex_);
        bandsTex_ = nullptr;
    }
    if (device && snowTex_) {
        SDL_ReleaseGPUTexture(device, snowTex_);
        snowTex_ = nullptr;
    }
    if (device && bandsStaging_) {
        SDL_ReleaseGPUTransferBuffer(device, bandsStaging_);
        bandsStaging_ = nullptr;
    }
    if (device && snowStaging_) {
        SDL_ReleaseGPUTransferBuffer(device, snowStaging_);
        snowStaging_ = nullptr;
    }
    bandsStagingCap_ = 0;
    snowStagingCap_ = 0;
    texSize_ = 0;
    snowTexSize_ = 0;
    reset();
}

bool CloudFieldState::uploadBands(SDL_GPUDevice* device, SDL_GPUCopyPass* copy, const float* rgba32f, int size) {
    if (!device || !rgba32f || size <= 0) return false;
    if (!bandsTex_ || texSize_ != size) {
        if (bandsTex_) SDL_ReleaseGPUTexture(device, bandsTex_);
        if (copy) {
            SDL_GPUTextureCreateInfo tinfo{};
            tinfo.type = SDL_GPU_TEXTURETYPE_2D_ARRAY;
            tinfo.format = SDL_GPU_TEXTUREFORMAT_R32G32B32A32_FLOAT;
            tinfo.usage = SDL_GPU_TEXTUREUSAGE_SAMPLER;
            tinfo.width = uint32_t(size);
            tinfo.height = uint32_t(size);
            tinfo.layer_count_or_depth = uint32_t(kTotalLayers);
            tinfo.num_levels = 1;
            tinfo.sample_count = SDL_GPU_SAMPLECOUNT_1;
            bandsTex_ = SDL_CreateGPUTexture(device, &tinfo);
            texSize_ = bandsTex_ ? size : 0;
            return bandsTex_ && uploadTexture2dArrayRgba32f(device, copy, bandsStaging_, bandsStagingCap_,
                                                            bandsTex_, rgba32f, uint32_t(size), uint32_t(size), uint32_t(kTotalLayers));
        }
        bandsTex_ = createTexture2dArrayRgba32f(device, rgba32f, uint32_t(size), uint32_t(size), uint32_t(kTotalLayers));
        texSize_ = bandsTex_ ? size : 0;
        return bandsTex_ != nullptr;
    }
    if (copy) {
        return uploadTexture2dArrayRgba32f(device, copy, bandsStaging_, bandsStagingCap_,
                                           bandsTex_, rgba32f, uint32_t(size), uint32_t(size), uint32_t(kTotalLayers));
    }
    return updateTexture2dArrayRgba32f(device, bandsTex_, rgba32f, uint32_t(size), uint32_t(size), uint32_t(kTotalLayers));
}

bool CloudFieldState::uploadSnow(SDL_GPUDevice* device, SDL_GPUCopyPass* copy, const float* rgba32f, int size) {
    if (!device || !rgba32f || size <= 0) return false;
    if (!snowTex_ || snowTexSize_ != size) {
        if (snowTex_) SDL_ReleaseGPUTexture(device, snowTex_);
        if (copy) {
            SDL_GPUTextureCreateInfo tinfo{};
            tinfo.type = SDL_GPU_TEXTURETYPE_2D_ARRAY;
            tinfo.format = SDL_GPU_TEXTUREFORMAT_R32G32B32A32_FLOAT;
            tinfo.usage = SDL_GPU_TEXTUREUSAGE_SAMPLER;
            tinfo.width = uint32_t(size);
            tinfo.height = uint32_t(size);
            tinfo.layer_count_or_depth = uint32_t(kSnowLayers);
            tinfo.num_levels = 1;
            tinfo.sample_count = SDL_GPU_SAMPLECOUNT_1;
            snowTex_ = SDL_CreateGPUTexture(device, &tinfo);
            snowTexSize_ = snowTex_ ? size : 0;
            return snowTex_ && uploadTexture2dArrayRgba32f(device, copy, snowStaging_, snowStagingCap_,
                                                           snowTex_, rgba32f, uint32_t(size), uint32_t(size), uint32_t(kSnowLayers));
        }
        snowTex_ = createTexture2dArrayRgba32f(device, rgba32f, uint32_t(size), uint32_t(size), uint32_t(kSnowLayers));
        snowTexSize_ = snowTex_ ? size : 0;
        return snowTex_ != nullptr;
    }
    if (copy) {
        return uploadTexture2dArrayRgba32f(device, copy, snowStaging_, snowStagingCap_,
                                           snowTex_, rgba32f, uint32_t(size), uint32_t(size), uint32_t(kSnowLayers));
    }
    return updateTexture2dArrayRgba32f(device, snowTex_, rgba32f, uint32_t(size), uint32_t(size), uint32_t(kSnowLayers));
}

void CloudFieldState::fillSnowUniforms(const std::array<double, 3>& renderOrigin, double seaLevel,
                                       glm::vec4& outPlace, glm::vec4& outGrid) const noexcept {
    if (!hasSnow_ || size_ <= 0 || cell_ <= 0.0) {
        outPlace = glm::vec4(0.0f);
        outGrid = glm::vec4(0.0f);
        return;
    }
    const double gx = (renderOrigin[0] - origin_[0]) / cell_ - 0.5;
    const double gz = (renderOrigin[2] - origin_[1]) / cell_ - 0.5;
    const int fx = int(std::floor(gx));
    const int fz = int(std::floor(gz));
    outPlace = glm::vec4(float(gx - double(fx)), float(gz - double(fz)), float(fx), float(fz));
    const float ashResolution = hasAshGround_ ? float(derivean::CloudProjection::AshGroundResolution) : 1.0f;
    outGrid = glm::vec4(float(1.0 / cell_), float(size_), ashResolution, float(seaLevel - renderOrigin[1]));
}

float CloudFieldState::slantTransmittance(const std::array<double, 3>& worldEye,
                                          const glm::vec3& dir, float fallbackCover) const noexcept {
    if (dir.y <= -0.02f) return 0.0f;
    const float slant = std::min(1.0f / std::max(dir.y, 0.12f), 5.0f);
    if (!hasField_ || size_ <= 0 || cell_ <= 0.0 || shownLayers_.empty()) {
        const float cov = std::clamp(fallbackCover, 0.0f, 1.0f);
        return std::clamp(1.0f - cov * (1.0f - std::exp(-1.4f * slant)), 0.0f, 1.0f);
    }
    const size_t cells = size_t(size_) * size_t(size_);
    float trans = 1.0f;
    for (int b = 0; b < kBands; ++b) {
        const size_t shapeOff = size_t(b * kBandLayers) * cells * 4u;
        if (shapeOff + cells * 4u > shownLayers_.size()) continue;
        // Sample band altitude at observer first, then project along `dir` to the cloud deck midpoint.
        const int cx0 = std::clamp(int(std::floor((worldEye[0] - origin_[0]) / cell_)), 0, size_ - 1);
        const int cz0 = std::clamp(int(std::floor((worldEye[2] - origin_[1]) / cell_)), 0, size_ - 1);
        const size_t idx0 = size_t(cz0) * size_t(size_) + size_t(cx0);
        const float baseY = shownLayers_[shapeOff + idx0 * 4u + 1u];
        const float topY = shownLayers_[shapeOff + idx0 * 4u + 2u];
        if (double(topY) <= worldEye[1]) continue; // observer is flying above this cloud band
        const double midY = 0.5 * (std::max(double(baseY), worldEye[1]) + double(topY));
        const double distH = std::max(0.0, midY - worldEye[1]) * double(slant);
        const double px = worldEye[0] + double(dir.x) * distH;
        const double pz = worldEye[2] + double(dir.z) * distH;
        const int cx = std::clamp(int(std::floor((px - origin_[0]) / cell_)), 0, size_ - 1);
        const int cz = std::clamp(int(std::floor((pz - origin_[1]) / cell_)), 0, size_ - 1);
        const size_t idx = size_t(cz) * size_t(size_) + size_t(cx);
        const float cov = std::clamp(shownLayers_[shapeOff + idx * 4u + 0u], 0.0f, 1.0f);
        const float tau = std::max(shownLayers_[shapeOff + idx * 4u + 3u], 0.0f);
        if (cov > 0.005f) {
            const float effTau = std::max(tau, cov * 1.2f) * slant * 0.85f;
            trans *= (1.0f - cov * (1.0f - std::exp(-effTau)));
        }
    }
    return std::clamp(trans, 0.0f, 1.0f);
}

void CloudFieldState::apply(const derivean::Frame& frame, double nowMs) {
    const bool snap = frame.timeJumped || frame.sphere.recentered;
    if (snap) {
        hasPrevOrigin_ = false;
        if (frame.timeJumped) hasHeadings_ = {false, false, false};
    }
    if (hasCalendar_) {
        const double dSec = frame.calendar.seconds - lastCalendarSec_;
        movedSec_ += std::clamp(dSec, -kLongestGust, kLongestGust);
    }
    lastCalendarSec_ = frame.calendar.seconds;
    hasCalendar_ = true;

    if (!frame.clouds) return;
    const auto& cf = frame.clouds->field;
    if (cf.size <= 0) return;

    const double nextCell = std::max(cf.cell, 100.0);
    const double nextSpan = std::max(cf.span, nextCell * double(cf.size));
    const bool dimsChanged = !hasField_
        || size_ != cf.size
        || std::abs(cell_ - nextCell) > 1e-3
        || std::abs(span_ - nextSpan) > 1e-3;
    const double dOrigX = frame.clouds->origin[0] - origin_[0];
    const double dOrigZ = frame.clouds->origin[1] - origin_[1];
    const bool originMoved = hasField_ && (std::abs(dOrigX) > 1e-3 || std::abs(dOrigZ) > 1e-3);

    size_ = cf.size;
    cell_ = nextCell;
    span_ = nextSpan;
    origin_ = frame.clouds->origin;

    std::vector<float> encoded;
    encodeCloudLayers(cf, encoded);

    const size_t cells = size_t(size_) * size_t(size_);
    std::vector<float> nextDepth(cells, 0.0f);
    for (size_t i = 0; i < cells; ++i) {
        double depth = 0.0;
        for (int b = 0; b < kBands; ++b) {
            if (i < cf.band[size_t(b)].opticalDepth.size()) depth += double(cf.band[size_t(b)].opticalDepth[i]);
        }
        nextDepth[i] = float(depth);
    }

    std::vector<float> encodedSnow;
    const bool hasNextSnow = cf.snowLine.size() >= cells && cf.snowLadder.size() >= cells * size_t(kSnowRungs);
    const auto& ashGround = frame.clouds->ashGround;
    const bool hasNextAsh = ashGround.size() == cells;
    if (hasNextSnow) {
        encodedSnow.assign(cells * 4u * size_t(kSnowLayers), 0.0f);
        for (size_t i = 0; i < cells; ++i) {
            const float* rungs = cf.snowLadder.data() + i * size_t(kSnowRungs);
            for (int l = 0; l < 3; ++l) {
                const size_t off = size_t(l) * cells * 4u + i * 4u;
                encodedSnow[off + 0] = rungs[l * 4 + 0];
                encodedSnow[off + 1] = rungs[l * 4 + 1];
                encodedSnow[off + 2] = rungs[l * 4 + 2];
                encodedSnow[off + 3] = rungs[l * 4 + 3];
            }
            const size_t l3 = 3u * cells * 4u + i * 4u;
            encodedSnow[l3 + 0] = cf.snowLine[i];
            if (hasNextAsh) encodedSnow[l3 + 1] = ashGround[i];
        }
    }

    bool remappedShift = false;
    int shiftX = 0;
    int shiftZ = 0;
    if (!dimsChanged && !snap && originMoved && shownLayers_.size() == encoded.size()) {
        const double cellsX = dOrigX / nextCell;
        const double cellsZ = dOrigZ / nextCell;
        const long long sx = std::llround(cellsX);
        const long long sz = std::llround(cellsZ);
        if (std::abs(cellsX - double(sx)) < 1e-3 && std::abs(cellsZ - double(sz)) < 1e-3
            && std::abs(sx) < size_ && std::abs(sz) < size_) {
            shiftX = int(sx);
            shiftZ = int(sz);
            // Reproject currently shown cells by (-sx, -sz) into the new grid origin so crossing a 12 km boundary has zero snap!
            remapShiftedGrid(shownLayers_, encoded, size_, kTotalLayers, 4, shiftX, shiftZ, fromLayers_);
            shownLayers_ = fromLayers_;
            toLayers_ = std::move(encoded);
            if (shownDepth_.size() == nextDepth.size()) {
                remapShiftedGrid(shownDepth_, nextDepth, size_, 1, 1, shiftX, shiftZ, fromDepth_);
                shownDepth_ = fromDepth_;
            } else {
                fromDepth_ = nextDepth;
                shownDepth_ = nextDepth;
            }
            toDepth_ = std::move(nextDepth);
            blendDurationMs_ = std::clamp(nowMs - arrivedMs_, 320.0, 2200.0);
            arrivedMs_ = nowMs;
            share_ = 0.0f;
            remappedShift = true;
        }
    }

    if (remappedShift) {
        // Already configured seamless shifted blend above.
    } else if (dimsChanged || originMoved || snap) {
        fromLayers_ = encoded;
        toLayers_ = encoded;
        shownLayers_ = encoded;
        fromDepth_ = nextDepth;
        toDepth_ = nextDepth;
        shownDepth_ = nextDepth;
        share_ = 1.0f;
        arrivedMs_ = nowMs;
        blendDurationMs_ = 1000.0;
    } else {
        fromLayers_ = shownLayers_;
        toLayers_ = std::move(encoded);
        fromDepth_ = (shownDepth_.size() == nextDepth.size()) ? shownDepth_ : nextDepth;
        toDepth_ = std::move(nextDepth);
        blendDurationMs_ = std::clamp(nowMs - arrivedMs_, 320.0, 2200.0);
        arrivedMs_ = nowMs;
        share_ = 0.0f;
    }

    for (int b = 0; b < kBands; ++b) {
        windX_[size_t(b)] = cf.band[size_t(b)].windX;
        windZ_[size_t(b)] = cf.band[size_t(b)].windZ;
    }

    // Mirror smooth snapshot blending + cell-shift remapping for 12-rung altitude snowLadder + snowLine.
    if (hasNextSnow) {
        if (remappedShift && hasSnow_ && shownSnowLayers_.size() == encodedSnow.size()) {
            remapShiftedGrid(shownSnowLayers_, encodedSnow, size_, kSnowLayers, 4, shiftX, shiftZ, fromSnowLayers_);
            if (hasAshGround_ || hasNextAsh) {
                constexpr int ratio = derivean::CloudProjection::AshGroundResolution;
                const size_t firstAsh = 3u * cells * 4u + 1u;
                for (int z = 0; z < size_; ++z) {
                    for (int x = 0; x < size_; ++x) {
                        const int oldX = x + shiftX * ratio;
                        const int oldZ = z + shiftZ * ratio;
                        const size_t to = firstAsh + 4u * (size_t(z) * size_t(size_) + size_t(x));
                        fromSnowLayers_[to] = (oldX >= 0 && oldX < size_ && oldZ >= 0 && oldZ < size_)
                            ? shownSnowLayers_[firstAsh + 4u * (size_t(oldZ) * size_t(size_) + size_t(oldX))]
                            : encodedSnow[to];
                    }
                }
            }
            shownSnowLayers_ = fromSnowLayers_;
            toSnowLayers_ = std::move(encodedSnow);
        } else if (!hasSnow_ || dimsChanged || originMoved || snap || shownSnowLayers_.size() != encodedSnow.size()) {
            fromSnowLayers_ = encodedSnow;
            toSnowLayers_ = encodedSnow;
            shownSnowLayers_ = std::move(encodedSnow);
        } else {
            fromSnowLayers_ = shownSnowLayers_;
            toSnowLayers_ = std::move(encodedSnow);
        }
        hasSnow_ = true;
        hasAshGround_ = hasNextAsh;
        dirtySnowUpload_ = true;
    }

    hasField_ = true;
    dirtyUpload_ = true;
}

bool CloudFieldState::update(SDL_GPUDevice* device, SDL_GPUCopyPass* copy,
                             const std::array<double, 3>& renderOrigin,
                             const std::array<double, 3>& worldEye, double nowMs,
                             CloudSkyGpu& outSky, CloudOverhead& outOverhead) {
    if (!hasField_ || size_ <= 0) return false;

    if (share_ < 1.0f && (nowMs - lastUploadMs_ >= kBlendUploadMs || dirtyUpload_)) {
        share_ = float(std::clamp((nowMs - arrivedMs_) / std::max(blendDurationMs_, 1.0), 0.0, 1.0));
        const size_t n = toLayers_.size();
        shownLayers_.resize(n);
        for (size_t i = 0; i < n; ++i) {
            shownLayers_[i] = fromLayers_[i] + (toLayers_[i] - fromLayers_[i]) * share_;
        }
        if (fromDepth_.size() == toDepth_.size()) {
            shownDepth_.resize(toDepth_.size());
            for (size_t i = 0; i < toDepth_.size(); ++i) {
                shownDepth_[i] = fromDepth_[i] + (toDepth_[i] - fromDepth_[i]) * share_;
            }
        }
        uploadBands(device, copy, shownLayers_.data(), size_);
        if (hasSnow_ && fromSnowLayers_.size() == toSnowLayers_.size() && !toSnowLayers_.empty()) {
            const size_t sn = toSnowLayers_.size();
            shownSnowLayers_.resize(sn);
            for (size_t i = 0; i < sn; ++i) {
                shownSnowLayers_[i] = fromSnowLayers_[i] + (toSnowLayers_[i] - fromSnowLayers_[i]) * share_;
            }
            uploadSnow(device, copy, shownSnowLayers_.data(), size_);
            dirtySnowUpload_ = false;
        }
        lastUploadMs_ = nowMs;
        dirtyUpload_ = false;
    } else if (dirtyUpload_) {
        uploadBands(device, copy, shownLayers_.data(), size_);
        lastUploadMs_ = nowMs;
        dirtyUpload_ = false;
    }

    if (dirtySnowUpload_ && !shownSnowLayers_.empty()) {
        uploadSnow(device, copy, shownSnowLayers_.data(), size_);
        dirtySnowUpload_ = false;
    }

    const double span = cell_ * double(size_);
    outSky.grid = glm::vec4(
        float((renderOrigin[0] - origin_[0]) / span),
        float((renderOrigin[2] - origin_[1]) / span),
        float(1.0 / span),
        float(size_));
    outSky.steerDatum.z = float(renderOrigin[1]);

    const double fx = (worldEye[0] - origin_[0]) / cell_;
    const double fz = (worldEye[2] - origin_[1]) / cell_;
    const int cx = std::clamp(int(std::floor(fx)), 0, size_ - 1);
    const int cz = std::clamp(int(std::floor(fz)), 0, size_ - 1);
    const size_t eyeIdx = size_t(cz) * size_t(size_) + size_t(cx);
    const size_t cells = size_t(size_) * size_t(size_);
    // Bilinearly sample already-blended shownLayers_ & shownDepth_ so sky/water/fog ambient never steps at cell or snapshot boundaries.
    double clearBilinear = 1.0;
    for (int b = 0; b < kBands; ++b) {
        const size_t shapeOff = size_t(b * kBandLayers) * cells * 4u;
        if (shapeOff + cells * 4u <= shownLayers_.size()) {
            const float c = std::clamp(sampleGridBilinear(shownLayers_.data() + shapeOff, size_, 4, 0, fx, fz), 0.0f, 1.0f);
            clearBilinear *= (1.0 - double(c));
        }
    }
    outOverhead.cover = float(1.0 - clearBilinear);
    outOverhead.opticalDepth = (shownDepth_.size() == cells)
        ? std::max(0.0f, sampleGridBilinear(shownDepth_.data(), size_, 1, 0, fx, fz))
        : 0.0f;

    const double dtWallSec = (lastUpdateMs_ > -1e8)
        ? std::clamp((nowMs - lastUpdateMs_) * 0.001, 0.0, 0.25)
        : 0.0;
    lastUpdateMs_ = nowMs;
    const double dOrigX = hasPrevOrigin_ ? (renderOrigin[0] - prevRenderOrigin_[0]) : 0.0;
    const double dOrigZ = hasPrevOrigin_ ? (renderOrigin[2] - prevRenderOrigin_[1]) : 0.0;
    double maxMoveM = 0.0;

    bool anyActive = false;
    for (int b = 0; b < kBands; ++b) {
        float low = 1e9f;
        float high = -1e9f;
        float maxPrecip = 0.0f;
        bool active = false;
        const size_t shapeOff = size_t(b * kBandLayers) * cells * 4u;
        const size_t formOff = shapeOff + cells * 4u;
        const int x0 = std::max(0, cx - kReach), x1 = std::min(size_ - 1, cx + kReach);
        const int z0 = std::max(0, cz - kReach), z1 = std::min(size_ - 1, cz + kReach);
        for (int z = z0; z <= z1; ++z) {
            for (int x = x0; x <= x1; ++x) {
                const size_t idx = size_t(z) * size_t(size_) + size_t(x);
                const float cov = shownLayers_[shapeOff + idx * 4u + 0u];
                if (cov >= 0.01f) {
                    active = true;
                    low = std::min(low, shownLayers_[shapeOff + idx * 4u + 1u]);
                    high = std::max(high, shownLayers_[shapeOff + idx * 4u + 2u]);
                }
                if (b == 0) {
                    maxPrecip = std::max(maxPrecip, shownLayers_[formOff + idx * 4u + 3u]);
                }
            }
        }
        outSky.range[b] = active ? glm::vec4(low, high, 1.0f, (b == 0) ? maxPrecip : 0.0f) : glm::vec4(0.0f);
        anyActive = anyActive || active;

        const float wx = (eyeIdx < windX_[size_t(b)].size()) ? windX_[size_t(b)][eyeIdx] : 2.0f;
        const float wz = (eyeIdx < windZ_[size_t(b)].size()) ? windZ_[size_t(b)][eyeIdx] : 0.0f;
        const double dWindX = double(wx) * movedSec_;
        const double dWindZ = double(wz) * movedSec_;
        drifts_[size_t(b)][0] += dWindX;
        drifts_[size_t(b)][1] += dWindZ;
        if (active) {
            maxMoveM = std::max(maxMoveM, std::hypot(dWindX, dWindZ));
        }

        const double windSpeed = std::hypot(double(wx), double(wz));
        if (windSpeed > 0.15) {
            const double hdg = std::atan2(double(wz), double(wx));
            if (!hasHeadings_[size_t(b)]) {
                headings_[size_t(b)] = hdg;
                hasHeadings_[size_t(b)] = true;
            } else {
                const double diff = std::atan2(std::sin(hdg - headings_[size_t(b)]), std::cos(hdg - headings_[size_t(b)]));
                const double alpha = std::clamp(dtWallSec * 0.45, 0.0, 0.25);
                headings_[size_t(b)] += diff * alpha;
            }
        }
        const double ax = std::cos(headings_[size_t(b)]);
        const double az = std::sin(headings_[size_t(b)]);
        if (b == 0) { outSky.wind01.x = float(ax); outSky.wind01.y = float(az); }
        else if (b == 1) { outSky.wind01.z = float(ax); outSky.wind01.w = float(az); }
        else { outSky.wind2Pad.x = float(ax); outSky.wind2Pad.y = float(az); }

        const double rep = kSmallRepeats[size_t(b)];
        const double dx = (renderOrigin[0] - drifts_[size_t(b)][0]) / rep;
        const double dz = (renderOrigin[2] - drifts_[size_t(b)][1]) / rep;
        if (!hasPrevOrigin_) {
            streakPhase_[size_t(b)][0] = fract((dx * ax + dz * az) / kStreakStretch);
            streakPhase_[size_t(b)][1] = fract(-dx * az + dz * ax);
        } else {
            const double stepX = (dOrigX - dWindX) / rep;
            const double stepZ = (dOrigZ - dWindZ) / rep;
            streakPhase_[size_t(b)][0] = fract(streakPhase_[size_t(b)][0] + (stepX * ax + stepZ * az) / kStreakStretch);
            streakPhase_[size_t(b)][1] = fract(streakPhase_[size_t(b)][1] + (-stepX * az + stepZ * ax));
        }
        outSky.drift[b] = glm::vec4(
            float(fract(dx)),
            float(fract(dz)),
            float(streakPhase_[size_t(b)][0]),
            float(streakPhase_[size_t(b)][1]));
    }
    movedSec_ = 0.0;
    lastMoveMeters_ = maxMoveM;
    prevRenderOrigin_ = {renderOrigin[0], renderOrigin[2]};
    hasPrevOrigin_ = true;
    outSky.steerDatum.x = float(fract((renderOrigin[0] - drifts_[0][0]) / kBroadRepeat));
    outSky.steerDatum.y = float(fract((renderOrigin[2] - drifts_[0][1]) / kBroadRepeat));
    return anyActive;
}

} // namespace derivean::render
