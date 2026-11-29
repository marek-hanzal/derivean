#include "clouds/fn/NoiseVolumes.hpp"
#include "gpu/type/GpuContext.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <thread>
#include <vector>

namespace derivean::render {
namespace {

struct Vec3f {
    float x{}, y{}, z{};
};

inline Vec3f pcgHash(uint32_t x, uint32_t y, uint32_t z) {
    uint32_t vx = x * 1664525u + 1013904223u;
    uint32_t vy = y * 1664525u + 1013904223u;
    uint32_t vz = z * 1664525u + 1013904223u;
    vx += vy * vz; vy += vz * vx; vz += vx * vy;
    vx ^= vx >> 16u; vy ^= vy >> 16u; vz ^= vz >> 16u;
    vx += vy * vz; vy += vz * vx; vz += vx * vy;
    constexpr float kInv = 1.0f / 4294967295.0f;
    return {float(vx) * kInv, float(vy) * kInv, float(vz) * kInv};
}

struct NoiseTable {
    int period{};
    std::vector<Vec3f> pts;   // [0..1] Worley feature point per cell
    std::vector<Vec3f> grads; // unit Perlin gradient per cell

    explicit NoiseTable(int p) : period(p), pts(size_t(p) * p * p), grads(size_t(p) * p * p) {
        for (int z = 0; z < p; ++z) {
            for (int y = 0; y < p; ++y) {
                for (int x = 0; x < p; ++x) {
                    const size_t idx = (size_t(z) * p + size_t(y)) * p + size_t(x);
                    const Vec3f h = pcgHash(uint32_t(x), uint32_t(y), uint32_t(z));
                    pts[idx] = h;
                    float gx = h.x * 2.0f - 1.0f;
                    float gy = h.y * 2.0f - 1.0f;
                    float gz = h.z * 2.0f - 1.0f;
                    const float invLen = 1.0f / std::max(std::sqrt(gx * gx + gy * gy + gz * gz), 1e-6f);
                    grads[idx] = {gx * invLen, gy * invLen, gz * invLen};
                }
            }
        }
    }

    inline int wrap(int c) const {
        int r = c % period;
        return r < 0 ? r + period : r;
    }

    float worley(float px, float py, float pz) const {
        const float sx = px * float(period), sy = py * float(period), sz = pz * float(period);
        const int cx = int(std::floor(sx)), cy = int(std::floor(sy)), cz = int(std::floor(sz));
        const float fx = sx - float(cx), fy = sy - float(cy), fz = sz - float(cz);
        float nearest = 1.0f;
        for (int dz = -1; dz <= 1; ++dz) {
            const int wz = wrap(cz + dz);
            const size_t zOff = size_t(wz) * period;
            for (int dy = -1; dy <= 1; ++dy) {
                const int wy = wrap(cy + dy);
                const size_t yzOff = (zOff + size_t(wy)) * period;
                for (int dx = -1; dx <= 1; ++dx) {
                    const Vec3f& pt = pts[yzOff + size_t(wrap(cx + dx))];
                    const float rx = pt.x + float(dx) - fx;
                    const float ry = pt.y + float(dy) - fy;
                    const float rz = pt.z + float(dz) - fz;
                    const float d2 = rx * rx + ry * ry + rz * rz;
                    if (d2 < nearest) nearest = d2;
                }
            }
        }
        return 1.0f - std::min(std::sqrt(nearest), 1.0f);
    }

    float perlin(float px, float py, float pz) const {
        const float sx = px * float(period), sy = py * float(period), sz = pz * float(period);
        const int cx = int(std::floor(sx)), cy = int(std::floor(sy)), cz = int(std::floor(sz));
        const float fx = sx - float(cx), fy = sy - float(cy), fz = sz - float(cz);
        const auto ease = [](float t) { return t * t * t * (t * (t * 6.0f - 15.0f) + 10.0f); };
        const float ex = ease(fx), ey = ease(fy), ez = ease(fz);
        const int x0 = wrap(cx), x1 = wrap(cx + 1);
        const int y0 = wrap(cy), y1 = wrap(cy + 1);
        const int z0 = wrap(cz), z1 = wrap(cz + 1);
        const int xs[2] = {x0, x1}, ys[2] = {y0, y1}, zs[2] = {z0, z1};
        const float wx[2] = {1.0f - ex, ex}, wy[2] = {1.0f - ey, ey}, wz[2] = {1.0f - ez, ez};
        float sum = 0.0f;
        for (int kz = 0; kz <= 1; ++kz) {
            const size_t zOff = size_t(zs[kz]) * period;
            for (int ky = 0; ky <= 1; ++ky) {
                const size_t yzOff = (zOff + size_t(ys[ky])) * period;
                for (int kx = 0; kx <= 1; ++kx) {
                    const Vec3f& g = grads[yzOff + size_t(xs[kx])];
                    const float dot = g.x * (fx - float(kx)) + g.y * (fy - float(ky)) + g.z * (fz - float(kz));
                    sum += wx[kx] * wy[ky] * wz[kz] * dot;
                }
            }
        }
        return sum;
    }
};

inline uint8_t toU8(float v) {
    return uint8_t(std::clamp(int(std::lround(std::clamp(v, 0.0f, 1.0f) * 255.0f)), 0, 255));
}

} // namespace

CloudNoiseVolumes createCloudNoiseVolumes(SDL_GPUDevice* device) {
    CloudNoiseVolumes out{};
    if (!device) return out;

    // Precompute period tables matching NoiseWgsl (coprime base periods 3, 4, 7, 11 + octaves x2, x4).
    const NoiseTable t3(3), t6(6), t12(12);
    const NoiseTable t4(4), t8(8), t16(16), t32(32);
    const NoiseTable t7(7), t14(14), t28(28);
    const NoiseTable t11(11), t22(22), t44(44);

    auto worleys3 = [](float x, float y, float z, const NoiseTable& a, const NoiseTable& b, const NoiseTable& c) {
        return a.worley(x, y, z) * 0.625f + b.worley(x, y, z) * 0.25f + c.worley(x, y, z) * 0.125f;
    };
    auto perlins3 = [](float x, float y, float z, const NoiseTable& a, const NoiseTable& b, const NoiseTable& c) {
        const float s = a.perlin(x, y, z) + b.perlin(x, y, z) * 0.5f + c.perlin(x, y, z) * 0.25f;
        return std::clamp(s * 0.85f + 0.5f, 0.0f, 1.0f);
    };

    constexpr uint32_t kShapeSize = 128;
    constexpr uint32_t kDetailSize = 32;
    constexpr uint32_t kCoverSteps = 32;

    std::vector<uint8_t> shapeBytes(size_t(kShapeSize) * kShapeSize * kShapeSize * 4u);
    std::vector<uint8_t> detailBytes(size_t(kDetailSize) * kDetailSize * kDetailSize * 4u);

    const unsigned hwThreads = std::max(1u, std::min(12u, std::thread::hardware_concurrency()));
    std::vector<std::thread> workers;
    workers.reserve(hwThreads);
    for (unsigned tid = 0; tid < hwThreads; ++tid) {
        workers.emplace_back([&, tid] {
            for (uint32_t z = tid; z < kShapeSize; z += hwThreads) {
                const float pz = (float(z) + 0.5f) / float(kShapeSize);
                for (uint32_t y = 0; y < kShapeSize; ++y) {
                    const float py = (float(y) + 0.5f) / float(kShapeSize);
                    const size_t rowBase = (size_t(z) * kShapeSize + size_t(y)) * kShapeSize * 4u;
                    for (uint32_t x = 0; x < kShapeSize; ++x) {
                        const float px = (float(x) + 0.5f) / float(kShapeSize);
                        const float soft = perlins3(px, py, pz, t3, t6, t12);
                        const float cellBase = worleys3(px, py, pz, t4, t8, t16);
                        const float w7 = t7.worley(px, py, pz);
                        const float cells = std::clamp(soft * 0.48f + cellBase * 0.52f + (w7 - 0.5f) * 0.16f, 0.0f, 1.0f);
                        const float swollen = cellBase + soft * (1.0f - cellBase);
                        const float bite = (1.0f - worleys3(px, py, pz, t7, t14, t28)) * 0.48f;
                        const float heaped = std::clamp((swollen - bite) / (1.0f - bite), 0.0f, 1.0f);
                        const float fine = worleys3(px, py, pz, t11, t22, t44);
                        const size_t dst = rowBase + size_t(x) * 4u;
                        shapeBytes[dst + 0] = toU8(heaped);
                        shapeBytes[dst + 1] = toU8(soft);
                        shapeBytes[dst + 2] = toU8(cells);
                        shapeBytes[dst + 3] = toU8(fine);
                    }
                }
            }
            for (uint32_t z = tid; z < kDetailSize; z += hwThreads) {
                const float pz = (float(z) + 0.5f) / float(kDetailSize);
                for (uint32_t y = 0; y < kDetailSize; ++y) {
                    const float py = (float(y) + 0.5f) / float(kDetailSize);
                    const size_t rowBase = (size_t(z) * kDetailSize + size_t(y)) * kDetailSize * 4u;
                    for (uint32_t x = 0; x < kDetailSize; ++x) {
                        const float px = (float(x) + 0.5f) / float(kDetailSize);
                        const size_t dst = rowBase + size_t(x) * 4u;
                        detailBytes[dst + 0] = toU8(worleys3(px, py, pz, t4, t8, t16));
                        detailBytes[dst + 1] = toU8(worleys3(px, py, pz, t8, t16, t32));
                        detailBytes[dst + 2] = toU8(perlins3(px, py, pz, t4, t8, t16));
                        detailBytes[dst + 3] = 255u;
                    }
                }
            }
        });
    }
    for (auto& w : workers) w.join();

    // Empirical CDF cover thresholds across 4 evenly spaced Z-slices of the generated shape volume.
    constexpr std::array<uint32_t, 4> kSlices = {14u, 47u, 81u, 114u};
    const size_t sampleCount = kSlices.size() * size_t(kShapeSize) * kShapeSize;
    std::array<uint8_t, (kCoverSteps + 1) * 4> levelBytes{};
    std::vector<uint8_t> channel;
    channel.reserve(sampleCount);
    for (int ch = 0; ch < 3; ++ch) {
        channel.clear();
        for (uint32_t z : kSlices) {
            const size_t sliceOff = size_t(z) * kShapeSize * kShapeSize * 4u;
            for (size_t i = 0; i < size_t(kShapeSize) * kShapeSize; ++i) {
                channel.push_back(shapeBytes[sliceOff + i * 4u + size_t(ch)]);
            }
        }
        std::sort(channel.begin(), channel.end());
        for (uint32_t i = 0; i <= kCoverSteps; ++i) {
            const size_t rank = std::min(channel.size() - 1,
                size_t(std::floor((1.0 - double(i) / double(kCoverSteps)) * double(channel.size()))));
            levelBytes[size_t(i) * 4u + size_t(ch)] = channel[rank];
        }
    }
    for (uint32_t i = 0; i <= kCoverSteps; ++i) levelBytes[size_t(i) * 4u + 3u] = 255u;

    out.shapes = createTexture3dRgba8(device, shapeBytes.data(), kShapeSize, kShapeSize, kShapeSize);
    out.details = createTexture3dRgba8(device, detailBytes.data(), kDetailSize, kDetailSize, kDetailSize);
    out.levels = createTextureRgba8(device, levelBytes.data(), kCoverSteps + 1u, 1u, false);
    if (!out.shapes || !out.details || !out.levels) {
        destroyCloudNoiseVolumes(device, out);
    }
    return out;
}

void destroyCloudNoiseVolumes(SDL_GPUDevice* device, CloudNoiseVolumes& vols) {
    if (!device) return;
    if (vols.shapes) { SDL_ReleaseGPUTexture(device, vols.shapes); vols.shapes = nullptr; }
    if (vols.details) { SDL_ReleaseGPUTexture(device, vols.details); vols.details = nullptr; }
    if (vols.levels) { SDL_ReleaseGPUTexture(device, vols.levels); vols.levels = nullptr; }
}

} // namespace derivean::render
