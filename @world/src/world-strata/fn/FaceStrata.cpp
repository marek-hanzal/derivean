#include "world-strata/fn/FaceStrata.hpp"

#include "world-body/fn/Ownership.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-volume/fn/SectorVolume.hpp"
#include "world-volume/fn/Volume.hpp"
#include <limits>
#include <map>
#include <numeric>

namespace derivean::world {
namespace {

// Van Oosterom & Strackee (1983), see docs/credits.md. Both triangles of the
// projected rectangle have the same unnormalised determinant. Factor it
// before normalisation so a very thin strip keeps its solid angle.
double rectangleSolidAngle(const VolumeBounds& bounds) {
    const auto& lower = bounds.lower;
    const auto& upper = bounds.upper;
    const double determinant = (upper[0] - lower[0]) * (upper[1] - lower[1]);
    const Vector3Double first{lower[0], lower[1], 1.};
    const Vector3Double opposite{upper[0], upper[1], 1.};
    const double firstLength = computeVectorLength(first);
    const double oppositeLength = computeVectorLength(opposite);
    const auto triangle = [&](Vector3Double corner) {
        const double denominator =
            (firstLength * oppositeLength + computeDotProduct(first, opposite)) * computeVectorLength(corner) +
            computeDotProduct(first, corner) * oppositeLength + computeDotProduct(opposite, corner) * firstLength;
        return 2. * std::atan2(determinant, denominator);
    };
    return triangle({lower[0], upper[1], 1.}) + triangle({upper[0], lower[1], 1.});
}

// Stop at adjacent representable positions, including a zero-width result
// when the physical stock is too thin to resolve at the face coordinate.
double cutPosition(const VolumeBounds& bounds, unsigned side, double volume) {
    const auto axis = side / 2;
    const bool positive = side % 2;
    const double angle = rectangleSolidAngle(bounds);
    auto slab = bounds;
    const auto enclosed = [&](double position) {
        (positive ? slab.lower : slab.upper)[axis] = position;
        return sectorVolumeCubicMeters(axis == 2 ? angle : rectangleSolidAngle(slab), slab.lower[2], slab.upper[2]);
    };
    double near = (positive ? bounds.upper : bounds.lower)[axis];
    double far = (positive ? bounds.lower : bounds.upper)[axis];
    for (;;) {
        const double middle = std::midpoint(near, far);
        if (middle == near || middle == far) {
            return std::abs(enclosed(near) - volume) <= std::abs(enclosed(far) - volume) ? near : far;
        }
        const auto measure = enclosed(middle);
        if (measure == volume) {
            return middle;
        }
        if (measure < volume) {
            near = middle;
        } else {
            far = middle;
        }
    }
}

double sectorVolume(const VolumeBounds& bounds) {
    return sectorVolumeCubicMeters(rectangleSolidAngle(bounds), bounds.lower[2], bounds.upper[2]);
}

VolumeBounds peel(VolumeBounds& remaining, const VolumeBounds& initial, unsigned side, double volume) {
    const auto axis = side / 2;
    auto slab = remaining;
    auto& front = (side % 2 ? remaining.upper : remaining.lower)[axis];
    const auto position = cutPosition(initial, side, volume);
    // Resolve panel displacement at unit ray scale even at a zero tangent.
    if (axis == 2 || std::abs(position - front) >= std::numeric_limits<double>::epsilon()) {
        front = position;
    }
    (side % 2 ? slab.lower : slab.upper)[axis] = front;
    return slab;
}

bool appendStack(const MaterialView& view, unsigned side, VolumeBounds& remaining, std::vector<MaterialStratum>& strata,
                 std::uint32_t donor = 0, double bandVolume = 0.) {
    const auto initial = remaining;
    const auto resolvedVolume = bandVolume ? sectorVolume(initial) : 0.;
    double cumulative = 0.;
    for (std::size_t ordinal = view.portions.size() - 1; ordinal > 0; --ordinal) {
        const auto& portion = view.portions[ordinal];
        if (portion.entrySide != side || (bandVolume && portion.entryRadialIndex != donor)) {
            continue;
        }
        const double support = portionSupportCubicMeters(*view.inventory, {view.owner, ordinal});
        if (!(support > 0.) || !std::isfinite(support)) {
            return false;
        }
        // Accumulate before rounding. Within a band distribute its resolved
        // volume proportionally and put the final portion against the exact
        // shared front even if the band radius rounded by one interval.
        cumulative += support;
        if (bandVolume && cumulative == bandVolume) {
            strata.push_back({ordinal, remaining});
            // Another portion may be smaller than the rounding interval
            // of this sum. Keep its ownership but never reuse the slab.
            const auto axis = side / 2;
            (side % 2 ? remaining.upper : remaining.lower)[axis] = (side % 2 ? initial.lower : initial.upper)[axis];
        } else {
            const double volume = bandVolume ? resolvedVolume * (cumulative / bandVolume) : cumulative;
            strata.push_back({ordinal, peel(remaining, initial, side, volume)});
        }
    }
    return true;
}

bool appendBands(const MaterialView& view, unsigned side, VolumeBounds& remaining,
                 std::vector<MaterialStratum>& strata) {
    std::map<std::uint32_t, double> volumes;
    double total = 0.;
    for (std::size_t ordinal = view.portions.size() - 1; ordinal > 0; --ordinal) {
        const auto& portion = view.portions[ordinal];
        if (portion.entrySide == side) {
            const double support = portionSupportCubicMeters(*view.inventory, {view.owner, ordinal});
            if (!(support > 0.) || !std::isfinite(support)) {
                return false;
            }
            volumes[portion.entryRadialIndex] += support;
            total += support;
        }
    }
    const auto& host = view.portions.front();
    const bool through = host.throughSide == side;
    if (through) {
        // After turnover, the promoted portion is the oldest in its band.
        // Its envelope must also contain the space occupied by fixed inserts.
        const auto& inventory = *view.inventory;
        double envelope = portionSupportCubicMeters(inventory, {view.owner, 0});
        if (const auto layout = inventory.layouts.find(view.owner); layout != inventory.layouts.end()) {
            envelope += volumeCubicMeters(*inventory.grid, view.owner) - layout->second.supportCubicMeters.front();
        }
        volumes[host.entryRadialIndex] += envelope;
        total += envelope;
    }
    // A through-flow occupies all space left by the other faces. Otherwise
    // each donor band ends at the same front. In both cases the radial
    // partition in r³ is independent of the sector's solid angle.
    const auto initial = remaining;
    const auto layer = through ? initial : peel(remaining, initial, side, total);
    const double fullVolume = sectorVolume(initial);
    double lower = layer.lower[2];
    double cumulative = 0.;
    for (const auto& [donor, volume] : volumes) {
        cumulative += volume;
        auto band = layer;
        band.lower[2] = lower;
        if (donor != volumes.rbegin()->first) {
            band.upper[2] = cutPosition(initial, 4, fullVolume * (cumulative / total));
        }
        lower = band.upper[2];
        if (!appendStack(view, side, band, strata, donor, volume)) {
            return false;
        }
        if (through && donor == host.entryRadialIndex) {
            remaining = band;
        }
    }
    return true;
}

} // namespace

bool appendFaceStrata(const MaterialView& view, unsigned side, VolumeBounds& remaining,
                      std::vector<MaterialStratum>& strata) {
    if (side < 4) {
        std::optional<std::uint32_t> donor;
        if (view.portions.front().throughSide == side) {
            donor = view.portions.front().entryRadialIndex;
        }
        for (const auto& portion : view.portions) {
            if (portion.entrySide == side) {
                if (donor && *donor != portion.entryRadialIndex) {
                    return appendBands(view, side, remaining, strata);
                }
                donor = portion.entryRadialIndex;
            }
        }
        if (!donor) {
            return true;
        }
    }
    return appendStack(view, side, remaining, strata);
}
} // namespace derivean::world
