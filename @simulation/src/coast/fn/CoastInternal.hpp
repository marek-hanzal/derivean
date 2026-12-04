#pragma once

#include "geometry/type/Vec3.hpp"
#include "ocean/constant/SeaLevel.hpp"

#include <array>
#include <vector>

namespace derivean::grid { struct IcoGrid; }

namespace derivean::coast {

struct MarineSurface {
    double head{ocean::DryWaterLevel};
    double open{};
};

struct WindWaves {
    geometry::Vec3 heading;
    double windScaleSquared{};
    double fetch{};
};

struct FetchSegment {
    double length;
    double sine;
    double cosine;
};

struct Retreat {
    std::array<double, 6> faceVolumeRate{}; // m³/yr of above-water cliff swept by each face
    double volumeRate{};
    double areaRate{};
    double volume{};
};

struct ShoreCuts {
    Retreat cover;
    Retreat bedrock;
};

const std::vector<FetchSegment>& cachedFetchSegments(const grid::IcoGrid& grid);
double traceFetch(const grid::IcoGrid& grid, const std::vector<MarineSurface>& sea,
                  const std::vector<FetchSegment>& segments, int cell, const WindWaves& waves);
double traceSwellFetch(const grid::IcoGrid& grid, const std::vector<MarineSurface>& sea,
                       const std::vector<FetchSegment>& segments, int offshoreCell,
                       const geometry::Vec3& onshoreNormal, double windScaleSquared);
double waveSurplus(const WindWaves& waves, double fetch, double critical, double breaking);
double platformShelterFactor(double offshoreDepth);

} // namespace derivean::coast
