#include "core/fn/Noise.hpp"
#include "core/fn/Hash.hpp"

namespace derivean::core {
namespace {

double fade(double t) { return t * t * t * (t * (t * 6 - 15) + 10); }
double fadeDeriv(double t) { return 30.0 * t * t * (t - 1.0) * (t - 1.0); }

int64_t lattice(int64_t index, int period) {
    if (period <= 0) return index;
    const int64_t rest = index % period;
    return rest < 0 ? rest + period : rest;
}

double corner(uint64_t seed, int64_t ix, int64_t iz, double dx, double dz, int period) {
    const uint64_t bits = hash(seed, lattice(ix, period), lattice(iz, period));
    // Sixteen evenly spaced gradient directions from a table-free integer hash.
    static constexpr double table[16][2] = {
        {1, 0}, {0.9239, 0.3827}, {0.7071, 0.7071}, {0.3827, 0.9239}, {0, 1}, {-0.3827, 0.9239},
        {-0.7071, 0.7071}, {-0.9239, 0.3827}, {-1, 0}, {-0.9239, -0.3827}, {-0.7071, -0.7071},
        {-0.3827, -0.9239}, {0, -1}, {0.3827, -0.9239}, {0.7071, -0.7071}, {0.9239, -0.3827}};
    const auto& gradient = table[bits & 15];
    return gradient[0] * dx + gradient[1] * dz;
}

} // namespace

double gradientNoise(uint64_t seed, double x, double z, int period) {
    const double fx = std::floor(x), fz = std::floor(z);
    const int64_t ix = int64_t(fx), iz = int64_t(fz);
    const double dx = x - fx, dz = z - fz;
    const double u = fade(dx), v = fade(dz);
    const double a = corner(seed, ix, iz, dx, dz, period);
    const double b = corner(seed, ix + 1, iz, dx - 1, dz, period);
    const double c = corner(seed, ix, iz + 1, dx, dz - 1, period);
    const double d = corner(seed, ix + 1, iz + 1, dx - 1, dz - 1, period);
    return 1.41421356 * mix(mix(a, b, u), mix(c, d, u), v);
}

double fractalNoise(uint64_t seed, double x, double z, int octaves, double gain, int period) {
    double sum = 0, amplitude = 1, total = 0;
    for (int octave = 0; octave < octaves; ++octave) {
        sum += amplitude * gradientNoise(seed + uint64_t(octave) * 0x51ed27, x, z, period);
        total += amplitude;
        amplitude *= gain;
        x *= 2;
        z *= 2;
        period *= 2;
    }
    return sum / total;
}

double ridgedNoise(uint64_t seed, double x, double z, int octaves, double gain, int period) {
    double sum = 0, amplitude = 1, total = 0;
    for (int octave = 0; octave < octaves; ++octave) {
        const double ridge = 1 - std::abs(gradientNoise(seed + uint64_t(octave) * 0x7f4a7c, x, z, period));
        sum += amplitude * ridge * ridge;
        total += amplitude;
        amplitude *= gain;
        x *= 2;
        z *= 2;
        period *= 2;
    }
    return sum / total;
}

double valueNoise3(uint64_t seed, double x, double y, double z) {
    const double fx = std::floor(x), fy = std::floor(y), fz = std::floor(z);
    const int64_t ix = int64_t(fx), iy = int64_t(fy), iz = int64_t(fz);
    const double u = fade(x - fx), v = fade(y - fy), w = fade(z - fz);
    const auto at = [&](int ox, int oy, int oz) {
        return unit(hash(seed, ix + ox, iy + oy, iz + oz)) * 2 - 1;
    };
    const double low = mix(mix(at(0, 0, 0), at(1, 0, 0), u), mix(at(0, 0, 1), at(1, 0, 1), u), w);
    const double high = mix(mix(at(0, 1, 0), at(1, 1, 0), u), mix(at(0, 1, 1), at(1, 1, 1), u), w);
    return mix(low, high, v);
}

double gradientNoise3(uint64_t seed, double x, double y, double z) {
    const double fx = std::floor(x), fy = std::floor(y), fz = std::floor(z);
    const int64_t ix = int64_t(fx), iy = int64_t(fy), iz = int64_t(fz);
    const double dx = x - fx, dy = y - fy, dz = z - fz;
    // The twelve directions to the edge midpoints of a cube, picked by hash (Perlin 2002).
    static constexpr double table[12][3] = {{1, 1, 0}, {-1, 1, 0}, {1, -1, 0}, {-1, -1, 0}, {1, 0, 1}, {-1, 0, 1},
                                            {1, 0, -1}, {-1, 0, -1}, {0, 1, 1}, {0, -1, 1}, {0, 1, -1}, {0, -1, -1}};
    const auto at = [&](int ox, int oy, int oz) {
        const double* g = table[hash(seed, ix + ox, iy + oy, iz + oz) % 12];
        return g[0] * (dx - ox) + g[1] * (dy - oy) + g[2] * (dz - oz);
    };
    const double u = fade(dx), v = fade(dy), w = fade(dz);
    const double low = mix(mix(at(0, 0, 0), at(1, 0, 0), u), mix(at(0, 1, 0), at(1, 1, 0), u), v);
    const double high = mix(mix(at(0, 0, 1), at(1, 0, 1), u), mix(at(0, 1, 1), at(1, 1, 1), u), v);
    return mix(low, high, w);
}

Noise3Grad gradientNoise3Grad(uint64_t seed, double x, double y, double z) {
    const double fx = std::floor(x), fy = std::floor(y), fz = std::floor(z);
    const int64_t ix = int64_t(fx), iy = int64_t(fy), iz = int64_t(fz);
    const double dx = x - fx, dy = y - fy, dz = z - fz;
    static constexpr double table[12][3] = {{1, 1, 0}, {-1, 1, 0}, {1, -1, 0}, {-1, -1, 0}, {1, 0, 1}, {-1, 0, 1},
                                            {1, 0, -1}, {-1, 0, -1}, {0, 1, 1}, {0, -1, 1}, {0, 1, -1}, {0, -1, -1}};
    const auto gradAt = [&](int ox, int oy, int oz) -> const double* {
        return table[hash(seed, ix + ox, iy + oy, iz + oz) % 12];
    };
    const double* g000 = gradAt(0, 0, 0);
    const double* g100 = gradAt(1, 0, 0);
    const double* g010 = gradAt(0, 1, 0);
    const double* g110 = gradAt(1, 1, 0);
    const double* g001 = gradAt(0, 0, 1);
    const double* g101 = gradAt(1, 0, 1);
    const double* g011 = gradAt(0, 1, 1);
    const double* g111 = gradAt(1, 1, 1);

    const double a = g000[0] * dx + g000[1] * dy + g000[2] * dz;
    const double b = g100[0] * (dx - 1.0) + g100[1] * dy + g100[2] * dz;
    const double c = g010[0] * dx + g010[1] * (dy - 1.0) + g010[2] * dz;
    const double d = g110[0] * (dx - 1.0) + g110[1] * (dy - 1.0) + g110[2] * dz;
    const double e = g001[0] * dx + g001[1] * dy + g001[2] * (dz - 1.0);
    const double f = g101[0] * (dx - 1.0) + g101[1] * dy + g101[2] * (dz - 1.0);
    const double g = g011[0] * dx + g011[1] * (dy - 1.0) + g011[2] * (dz - 1.0);
    const double h = g111[0] * (dx - 1.0) + g111[1] * (dy - 1.0) + g111[2] * (dz - 1.0);

    const double u = fade(dx), v = fade(dy), w = fade(dz);
    const double du = fadeDeriv(dx), dv = fadeDeriv(dy), dw = fadeDeriv(dz);

    const double k1 = b - a;
    const double k2 = c - a;
    const double k3 = e - a;
    const double k4 = a - b - c + d;
    const double k5 = a - c - e + g;
    const double k6 = a - b - e + f;
    const double k7 = -a + b + c - d + e - f - g + h;

    const double val = a + k1 * u + k2 * v + k3 * w + k4 * u * v + k5 * v * w + k6 * w * u + k7 * u * v * w;
    const auto interpAxis = [&](int axis) {
        const double low = mix(mix(g000[axis], g100[axis], u), mix(g010[axis], g110[axis], u), v);
        const double high = mix(mix(g001[axis], g101[axis], u), mix(g011[axis], g111[axis], u), v);
        return mix(low, high, w);
    };
    return {
        val,
        interpAxis(0) + du * (k1 + k4 * v + k6 * w + k7 * v * w),
        interpAxis(1) + dv * (k2 + k5 * w + k4 * u + k7 * w * u),
        interpAxis(2) + dw * (k3 + k6 * u + k5 * v + k7 * u * v),
    };
}

void rotateNoise3(double& x, double& y, double& z) {
    // Exact orthonormal matrix (R^T R = I, det = +1, zero axis-aligned entries).
    const double nx = 0.856 * x - 0.480 * y - 0.192 * z;
    const double ny = 0.192 * x + 0.640 * y - 0.744 * z;
    const double nz = 0.480 * x + 0.600 * y + 0.640 * z;
    x = nx;
    y = ny;
    z = nz;
}

void unrotateNoise3(double& x, double& y, double& z) {
    const double nx =  0.856 * x + 0.192 * y + 0.480 * z;
    const double ny = -0.480 * x + 0.640 * y + 0.600 * z;
    const double nz = -0.192 * x - 0.744 * y + 0.640 * z;
    x = nx;
    y = ny;
    z = nz;
}

double fractalNoise3(uint64_t seed, double x, double y, double z, int octaves, double gain) {
    double sum = 0, amplitude = 1, total = 0;
    for (int octave = 0; octave < octaves; ++octave) {
        sum += amplitude * gradientNoise3(seed + uint64_t(octave) * 0x51ed27, x, y, z);
        total += amplitude;
        amplitude *= gain;
        rotateNoise3(x, y, z);
        x *= 2.03;
        y *= 2.03;
        z *= 2.03;
    }
    return sum / total;
}

CellularSite cellularNoise(uint64_t seed, double x, double z, double jitter, int period) {
    const int64_t ix = int64_t(std::floor(x)), iz = int64_t(std::floor(z));
    CellularSite result;
    result.nearest = result.second = 1e30;
    for (int64_t cz = iz - 2; cz <= iz + 2; ++cz) {
        for (int64_t cx = ix - 2; cx <= ix + 2; ++cx) {
            const int64_t keyX = lattice(cx, period), keyZ = lattice(cz, period);
            const Vec2 site{double(cx) + 0.5 + jitter * (unit(hash(seed, keyX, keyZ, 1)) - 0.5),
                            double(cz) + 0.5 + jitter * (unit(hash(seed, keyX, keyZ, 2)) - 0.5)};
            const double distance = length(site - Vec2{x, z});
            if (distance < result.nearest) {
                result.second = result.nearest;
                result.otherX = result.cellX;
                result.otherZ = result.cellZ;
                result.other = result.site;
                result.nearest = distance;
                result.cellX = keyX;
                result.cellZ = keyZ;
                result.site = site;
            } else if (distance < result.second) {
                result.second = distance;
                result.otherX = keyX;
                result.otherZ = keyZ;
                result.other = site;
            }
        }
    }
    return result;
}

} // namespace derivean::core
