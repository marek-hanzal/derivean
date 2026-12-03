#pragma once

#include "petrology/constant/Crust.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::sim {

// Conrad & Lithgow-Bertelloni (2004) §3–4; Schellart et al. (2007), credits/planet.md:
// maximum overriding-margin trench-suction share of net horizontal slab pull.
inline constexpr double MaxTrenchSuctionShare = 0.50;

// Original lithology equivalents and liquid-equivalent water, all in m³.
struct SlabPathMaterial {
    double basalt{}, basaltSediment{}, felsicSediment{}, residue{};
    double shallowWater{}, buriedWater{};
    double shallowFluidWater{}, buriedFluidWater{};
    double carbonateMol{}; // mol of carbonate and its associated calcium carried with the rock

    bool operator==(const SlabPathMaterial&) const = default;
};

struct SlabPathIntake {
    SlabPathMaterial material;
    double basaltTopPressurePa{}, basaltBasePressurePa{};
    double basaltKelvin{}, basaltTemperatureSpanK{};
    double shallowBasaltShare{-1.0}; // <0 disables P-T MORB dehydration fallback
    double thermalExcessKg{}; // the cold mantle root, separate from the rock inventory
    double thermalThicknessM{};

    bool operator==(const SlabPathIntake&) const = default;
};

struct SlabPathParcel {
    double nearM{}, farM{}; // current length interval along the descending slab
    SlabPathIntake intake;

    bool operator==(const SlabPathParcel&) const = default;
};

// Small-buffer head-indexed queue replacing std::deque and avoiding heap allocations
// for typical 1-parcel shallow trenches while keeping SlabPathContact compact (192 B).
struct SlabParcelQueue {
    static constexpr size_t InlineCap = 1;
    static_assert(InlineCap == 1, "move constructor/assignment copy only inlineBuf[0]");
    std::array<SlabPathParcel, InlineCap> inlineBuf{};
    std::vector<SlabPathParcel> heap;
    uint32_t head{};
    uint8_t inlineSize{};
    bool useHeap{};

    SlabParcelQueue() = default;
    SlabParcelQueue(const SlabParcelQueue&) = default;
    SlabParcelQueue& operator=(const SlabParcelQueue&) = default;
    SlabParcelQueue(SlabParcelQueue&& other) noexcept
        : heap(std::move(other.heap)),
          head(other.head), inlineSize(other.inlineSize), useHeap(other.useHeap) {
        if (!useHeap && inlineSize > head) inlineBuf[0] = other.inlineBuf[0];
        other.head = 0;
        other.inlineSize = 0;
        other.useHeap = false;
    }
    SlabParcelQueue& operator=(SlabParcelQueue&& other) noexcept {
        if (this != &other) {
            heap = std::move(other.heap);
            other.heap.clear();
            head = other.head;
            inlineSize = other.inlineSize;
            useHeap = other.useHeap;
            if (!useHeap && inlineSize > head) inlineBuf[0] = other.inlineBuf[0];
            other.head = 0;
            other.inlineSize = 0;
            other.useHeap = false;
        }
        return *this;
    }

    SlabPathParcel* data() { return useHeap ? heap.data() : inlineBuf.data(); }
    const SlabPathParcel* data() const { return useHeap ? heap.data() : inlineBuf.data(); }
    size_t totalCount() const { return useHeap ? heap.size() : size_t(inlineSize); }

    bool empty() const { return size_t(head) >= totalCount(); }
    size_t size() const { return totalCount() - size_t(head); }
    SlabPathParcel& front() { return data()[head]; }
    const SlabPathParcel& front() const { return data()[head]; }
    SlabPathParcel& back() { return data()[totalCount() - 1]; }
    const SlabPathParcel& back() const { return data()[totalCount() - 1]; }
    SlabPathParcel* begin() { return data() + head; }
    SlabPathParcel* end() { return data() + totalCount(); }
    const SlabPathParcel* begin() const { return data() + head; }
    const SlabPathParcel* end() const { return data() + totalCount(); }
    void reserve(size_t count) {
        if (count > InlineCap && !useHeap) {
            heap.reserve(count);
            for (size_t i = head; i < inlineSize; ++i) heap.push_back(inlineBuf[i]);
            head = 0;
            inlineSize = 0;
            useHeap = true;
        } else if (useHeap) {
            heap.reserve(size_t(head) + count);
        }
    }
    void push_back(const SlabPathParcel& p) {
        if (!useHeap) {
            if (inlineSize == InlineCap && head > 0) {
                const uint8_t count = uint8_t(inlineSize - head);
                for (uint8_t i = 0; i < count; ++i) inlineBuf[i] = inlineBuf[head + i];
                inlineSize = count;
                head = 0;
            }
            if (inlineSize < InlineCap) {
                inlineBuf[inlineSize++] = p;
                return;
            }
            heap.reserve(4);
            for (size_t i = head; i < inlineSize; ++i) heap.push_back(inlineBuf[i]);
            head = 0;
            inlineSize = 0;
            useHeap = true;
        }
        heap.push_back(p);
    }
    void pop_front() {
        ++head;
        if (!useHeap) {
            if (head >= inlineSize) {
                inlineSize = 0;
                head = 0;
            }
        } else if (size_t(head) >= heap.size()) {
            heap.clear();
            head = 0;
        } else if (head >= 8 && size_t(head) * 2 >= heap.size()) {
            heap.erase(heap.begin(), heap.begin() + ptrdiff_t(head));
            head = 0;
        }
    }
    void pop_back() {
        if (!useHeap) {
            --inlineSize;
            if (head >= inlineSize) {
                inlineSize = 0;
                head = 0;
            }
        } else {
            heap.pop_back();
            if (size_t(head) >= heap.size()) {
                heap.clear();
                head = 0;
            }
        }
    }
    void clear() {
        heap.clear();
        head = 0;
        inlineSize = 0;
        useHeap = false;
    }
    bool operator==(const SlabParcelQueue& other) const {
        return size() == other.size() && std::equal(begin(), end(), other.begin());
    }
};

struct SlabPath {
    SlabParcelQueue pending; // oldest and deepest first
    double signedAttachedKg{};
    double dipRad{petrology::SlabDefaultDipRad}; // dynamic slab dip angle (rad; Lallemand et al. 2005)
    double rollbackPropensity{};      // 0..1 dimensionless rollback drive (Schellart et al. 2007)
    double rollbackSpeedMPerYr{};     // m/yr seaward trench-retreat speed (Funiciello et al. 2008)

    bool operator==(const SlabPath&) const = default;
};

struct SlabDynamicsInput {
    double donorLidM{};
    double donorIntactTeM{};
    double donorExcessKgM2{};            // pre-eclogite column buoyancy anomaly (kg/m², >0 dense)
    double overridingTrenchwardMPerYr{}; // overriding-plate velocity toward trench in mantle frame (m/yr)
    double convergenceMPerYr{};          // trench-normal convergence rate (m/yr)
    double mantleViscRatio{1.0};         // mantleSolidViscosityRatio(ambientK)
};

struct SlabDynamics {
    double dipRad{petrology::SlabDefaultDipRad};  // dynamic upper-mantle slab dip (rad)
    double rollbackSpeedMPerYr{};      // seaward trench-retreat velocity (m/yr, >= 0)
    double rollbackPropensity{};       // 0..1 dimensionless rollback drive
    double arcOffsetM{petrology::SlabArcOffsetM}; // horizontal trench-to-arc offset H_arc / tan(dip) (m)
    double arcPathM{petrology::SlabArcPathM};     // down-dip trench-to-arc path length H_arc / sin(dip) (m)
};

struct SlabPathAdvance {
    SlabPathMaterial delivered;
    double deliveredExcessKg{};
    double dissolvedCarbonateMol{}; // carbonate dissolved by slab pore fluid at arc depth (Lan et al. 2023)
    double arcTopPressurePa{};      // felsic-sediment-weighted slab top pressure at arc exit
    double arcTopKelvin{};          // felsic-sediment-weighted slab top temperature at arc exit
    double deliveredThermalDeficitJ{}; // J thermal enthalpy deficit carried into deep slab stock
};

struct SlabPathReturn {
    SlabPathMaterial material;
    double areaM2{};
    double lidVolumeM3{};
    double remainingWaterM3{};
};

// Net horizontal slab-pull transmission efficiency (~14% of negative buoyancy weight;
// Schellart 2004; Conrad & Lithgow-Bertelloni 2002; Forsyth & Uyeda 1975; Turcotte & Schubert
// 2014, credits/planet.md), horizontal slab-pull ceiling (5.3 TN/m), and upper-mantle deep-slab
// residence time (24 Myr; Syracuse et al. 2010; Stein & Stein 1996).
inline constexpr double SlabStressGuideEfficiency = 0.14;
inline constexpr double MaxNetSlabPullNPerM = 5.3e12;
inline constexpr double DeepSlabResidenceYears = 24.0e6;
// Gao & Wang (2014), credits/planet.md: representative megathrust shear stress (~15 MPa)
// at plate-boundary reference strain rate (~5e-15 s^-1, ~3 cm/yr across ~200 km).
inline constexpr double MegathrustShearStressPa = 15.0e6;
inline constexpr double MegathrustRefStrainPerSec = 5.0e-15;
inline constexpr double MegathrustViscosityPaS = MegathrustShearStressPa / (2.0 * MegathrustRefStrainPerSec);
// Li & Gurnis (2024), credits/planet.md: characteristic shear-zone weakening slip (~6 km).
inline constexpr double SlabFaultWeakeningSlipM = 6'000.0;

inline constexpr double inheritedFaultStrengthShare(double slipM) {
    return 1.0 - (1.0 - petrology::MinFaultFriction) * std::clamp(slipM / SlabFaultWeakeningSlipM, 0.0, 1.0);
}

inline constexpr double slabBendRadiusM() {
    return (petrology::SlabArcOffsetM * petrology::SlabArcOffsetM + petrology::SlabArcDepthM * petrology::SlabArcDepthM) / (2.0 * petrology::SlabArcDepthM);
}
// Dip-dependent slab geometry (Syracuse & Abers 2006; Lallemand et al. 2005; Buffett & Rowley 2006):
// descent sin(dip), trench-to-arc offset H_arc / tan(dip), down-dip path H_arc / sin(dip),
// and circular hinge bend radius H_arc / (1 - cos(dip)).
double slabDescent(double dipRad);
double slabArcOffsetM(double dipRad);
double slabArcPathM(double dipRad);
double slabBendRadiusM(double dipRad);
// Dynamic slab dip, trench-retreat velocity, and dip-dependent arc geometry from slab
// negative buoyancy, flexural bending resistance, upper-plate motion in the mantle reference
// frame, and Stokes mantle return-flow drag (Lallemand, Heuret & Boutelier 2005; Heuret &
// Lallemand 2005; Schellart et al. 2007, 2008; Funiciello et al. 2008; Syracuse & Abers 2006).
SlabDynamics computeSlabDynamics(const SlabDynamicsInput& input);
// Seaward trench-suction traction per trench metre (N/m) exerted on the overriding margin
// during slab rollback (Conrad & Lithgow-Bertelloni 2004; Schellart et al. 2007; Lallemand et al. 2005).
double slabTrenchSuctionNPerM(double netSlabPullNPerM, double dipRad, double rollbackPropensity);
// Lallemand et al. (2008) Eqs. 3–5; Buffett & Rowley (2006); Turcotte & Schubert (2014):
// elastic-plastic slab bending force per trench metre D(T_e,bend) / (2 R_bend^2) with plastic
// bending yield bound derived from Byerlee/Anderson yield moment equivalence.
double slabBendingForceNPerM(double intactElasticThicknessM, double donorLidM, double dipRad = -1.0);
// Physical trench-hinge resistance (N/m) combining elastic-plastic bending (Lallemand et al. 2008;
// Buffett & Rowley 2006) and megathrust contact shear resistance across Wada & Wang (2009)
// decoupling depth (min(donorLidM, ArcDecouplingDepthM) / sin(dip); Gao & Wang 2014).
double slabHingeResistanceNPerM(double intactElasticThicknessM, double donorLidM, double dipRad = -1.0);
// Attached slab mass per trench metre (kg/m) whose down-dip gravitational pull (g * sin(dip))
// overcomes the weakened megathrust hinge resistance (MinFaultFriction * hinge; Gao & Wang 2014).
double activeSlabPullThresholdKgPerM(double intactElasticThicknessM, double donorLidM, double dipRad = -1.0);
// Watts (2001) Eq. 3.16; Turcotte & Schubert (2014) Eq. 3.128: flexural outer-rise half-wavelength
// pi * alpha = pi * (4 D(T_e) / ((rho_m - rho_w) g))^(1/4), evaluated with IEEE-754 exact sqrt.
double outerRiseFlexuralHalfWaveM(double intactElasticThicknessM);
inline constexpr double slabPathBurialM(double acceptedDistanceM) { return acceptedDistanceM * petrology::SlabDescent; }
inline constexpr double slabPathDistanceM(double burialM) { return burialM / petrology::SlabDescent; }
double slabPathBurialM(double acceptedDistanceM, double dipRad);
double slabPathDistanceM(double burialM, double dipRad);
SlabPathMaterial slabPathInventory(const SlabPath& path);

// Material enters at the trench and travels only with accepted underthrusting.
// Only the portion that passes the represented arc depth enters deep transit.
SlabPathAdvance advanceSlabPath(SlabPath& path, double acceptedDistanceM, SlabPathIntake intake,
                                double dtYears, double ambientKelvin);

// Fast-path for stalled shallow slabs (zero accepted distance, zero incoming material):
// conducts heat, updates signedAttachedKg, and returns remaining path water in a single pass.
double advanceSlabPathStalled(SlabPath& path, double dtYears, double ambientKelvin);

// Buoyant exhumation back up the dipping interface when net buoyancy exceeds
// trench compression plus attached deep pull, conserving rock, water, carbon, and lid.
SlabPathReturn retreatSlabPath(SlabPath& path, double distanceM, double trenchLengthM,
                               double dtYears, double ambientKelvin);

} // namespace derivean::sim
