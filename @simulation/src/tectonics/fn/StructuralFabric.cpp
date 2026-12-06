#include "tectonics/fn/StructuralFabric.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"
#include "ocean/fn/Marine.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "physics/constant/Earth.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/fn/BasinSubsidence.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/GeologicalMemory.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/type/CrustState.hpp"
#include "tectonics/type/TectonicsState.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <vector>

namespace derivean::tectonics {
namespace {

constexpr double TectonicRefStrainPerYear = 1.0e-15 * astronomy::JulianYear;
// Andersonian (1951) & USGS fault kinematics throw-to-heave ratios tan(dip):
// ~30 deg thrust/reverse (tan 30 = 1/sqrt(3), hanging wall UP +) vs ~60 deg normal (tan 60 = sqrt(3), DOWN -).
constexpr double ThrustThrowRatio = std::numbers::inv_sqrt3;
constexpr double NormalThrowRatio = std::numbers::sqrt3;
// Characteristic finite shear/shortening slip for LPO fabric saturation (~40 km; Vauchez et al. 1998; Tommasi & Vauchez 2001).
constexpr double FabricSaturationSlipM = 40'000.0;

inline NematicTensor addNematic(const NematicTensor& a, const NematicTensor& b) { return {a.xx + b.xx, a.yy + b.yy, a.zz + b.zz, a.xy + b.xy, a.xz + b.xz, a.yz + b.yz}; }
inline NematicTensor scaleNematic(const NematicTensor& a, double s) { return {a.xx * s, a.yy * s, a.zz * s, a.xy * s, a.xz * s, a.yz * s}; }
struct EdgeStepDelta { double thrustM{}, normalM{}, strikeAbsM{}; uint8_t activeFlags{}; }; // bit0=close,1=open,2=transform

} // namespace

void updateStructuralFabric(const TectonicsContext& ctx, double dtYears,
                            std::span<const double> stepEdgeSlip, core::Workers* workers) {
    if (!ctx.grid) return;
    const grid::IcoGrid& grid = *ctx.grid;
    const std::size_t nCells = std::size_t(grid.cells);
    const std::size_t nEdges = grid.edges.size();
    auto& fabric = ctx.tectonics.fabric;
    if (fabric.cells.size() != nCells) fabric.cells.assign(nCells, CellFabric{});
    if (fabric.edges.size() != nEdges) fabric.edges.assign(nEdges, EdgeKinematics{});

    const double lidBaseK = std::min(petrology::PrimordialSolidusK, ctx.mantlePotentialKelvin);
    const double jamM = continentalJamThicknessM(std::max(0.0, lidBaseK - ctx.surfaceKelvin));
    const bool hasVel = ctx.lid.velocity.size() == nCells;
    const bool hasFelsic = ctx.crust.felsic.size() == nCells;
    const bool hasElev = ctx.elevation.size() == nCells;
    const bool hasSlip = stepEdgeSlip.size() == nEdges;
    const double dt = std::max(0.0, dtYears);

    std::vector<int8_t> overrideSign(nEdges, 0);
    for (const auto& contact : ctx.tectonics.underthrust) {
        if (contact.edge < 0 || std::size_t(contact.edge) >= nEdges) continue;
        const auto& edge = grid.edges[std::size_t(contact.edge)];
        if (edge.right == contact.donor) overrideSign[std::size_t(contact.edge)] = 1;
        else if (edge.left == contact.donor) overrideSign[std::size_t(contact.edge)] = -1;
    }

    std::vector<EdgeStepDelta> edgeDelta(nEdges);
    std::vector<uint8_t> edgeActiveMask(nEdges, 0);
    const auto updateEdges = [&](int begin, int end) {
        for (int e = begin; e < end; ++e) {
            const std::size_t ei = std::size_t(e);
            const auto& edge = grid.edges[ei];
            const std::size_t l = std::size_t(edge.left), r = std::size_t(edge.right);
            auto& ek = fabric.edges[ei];
            if (lithosphereDepthAt(ctx.lid, ctx.lithosphereM, l) <= 0.0
                || lithosphereDepthAt(ctx.lid, ctx.lithosphereM, r) <= 0.0) { ek = {}; continue; }
            const double fL = hasFelsic ? ctx.crust.felsic[l] / grid.area[l] : 0.0;
            const double fR = hasFelsic ? ctx.crust.felsic[r] / grid.area[r] : 0.0;
            const bool leftCont = fL >= jamM || cratonShareAt(ctx.crust, l) > CratonStabilityKeelThreshold;
            const bool rightCont = fR >= jamM || cratonShareAt(ctx.crust, r) > CratonStabilityKeelThreshold;
            const double subSlipM = hasSlip ? std::max(0.0, stepEdgeSlip[ei]) : 0.0;
            const double vThresh = 0.5 * TectonicRefStrainPerYear * edge.distance;
            double vNormal = 0.0, vTangent = 0.0;
            if (hasVel) {
                const geometry::Vec3 mid = normalized(grid.centre[l] + grid.centre[r]);
                const geometry::Vec3 vL = parallelTransportTangentS2(ctx.lid.velocity[l], grid.centre[l], mid);
                const geometry::Vec3 vR = parallelTransportTangentS2(ctx.lid.velocity[r], grid.centre[r], mid);
                const geometry::Vec3 dv = vL - vR;
                vNormal = dot(dv, edge.normal);
                vTangent = dot(dv, normalized(cross(mid, edge.normal)));
            }
            const double speed = std::sqrt(vNormal * vNormal + vTangent * vTangent);
            if (speed >= vThresh || subSlipM > 0.0 || overrideSign[ei] != 0) {
                edgeActiveMask[ei] = 1;
                int8_t hangSign = overrideSign[ei] != 0 ? overrideSign[ei] : ek.hangingWallSign;
                if (hangSign == 0) {
                    const double elevL = hasElev ? double(ctx.elevation[l]) : 0.0;
                    const double elevR = hasElev ? double(ctx.elevation[r]) : 0.0;
                    if (std::abs(fL - fR) > 100.0) hangSign = fL > fR ? 1 : -1;
                    else if (std::abs(elevL - elevR) > 1.0) hangSign = elevL > elevR ? 1 : -1;
                    else hangSign = 1;
                }
                if (ek.hangingWallSign != 0 && ek.hangingWallSign != hangSign) ek.cumulativeThrowM = -ek.cumulativeThrowM;
                ek.hangingWallSign = hangSign;
                const double dShortM = std::max(subSlipM, std::max(0.0, vNormal) * dt);
                const double dExtM = std::max(0.0, -vNormal) * dt;
                const double dStrikeM = vTangent * dt;
                if (dShortM > 0.0 && (vNormal >= 0.5 * vThresh || subSlipM > 0.0)) {
                    ek.cumulativeThrowM += float(ThrustThrowRatio * dShortM);
                    ek.cumulativeThrustM += float(dShortM);
                    edgeDelta[ei].thrustM = dShortM; edgeDelta[ei].activeFlags |= 1u;
                } else if (dExtM > 0.0 && -vNormal >= 0.5 * vThresh) {
                    ek.cumulativeThrowM -= float(NormalThrowRatio * dExtM);
                    ek.cumulativeNormalM += float(dExtM);
                    edgeDelta[ei].normalM = dExtM; edgeDelta[ei].activeFlags |= 2u;
                }
                if (std::abs(vTangent) >= vThresh && dt > 0.0) {
                    ek.cumulativeStrikeSlipM += float(dStrikeM);
                    ek.cumulativeStrikeSlipAbsM += float(std::abs(dStrikeM));
                    edgeDelta[ei].strikeAbsM = std::abs(dStrikeM); edgeDelta[ei].activeFlags |= 4u;
                }
                const double absTan = std::abs(vTangent);
                if ((subSlipM > 0.0 || overrideSign[ei] != 0) && !(leftCont && rightCont)) ek.boundary = BoundaryClass::ActiveTrench;
                else if ((vNormal >= vThresh || subSlipM > 0.0) && leftCont && rightCont) ek.boundary = BoundaryClass::Suture;
                else if (vNormal <= -0.25 * vThresh && absTan >= 0.5 * vThresh && absTan > 0.5 * std::abs(vNormal)) ek.boundary = BoundaryClass::PullApart;
                else if (absTan >= vThresh && absTan >= 1.5 * std::abs(vNormal)) ek.boundary = BoundaryClass::Transform;
                else if (vNormal <= -0.5 * vThresh) ek.boundary = BoundaryClass::Rift;
                else if (vNormal >= 0.5 * vThresh) ek.boundary = (leftCont && rightCont) ? BoundaryClass::Suture : BoundaryClass::ActiveTrench;
                else if (absTan >= 0.5 * vThresh) ek.boundary = BoundaryClass::Transform;
            } else {
                if (ek.boundary == BoundaryClass::ActiveTrench) {
                    if (leftCont && rightCont) ek.boundary = BoundaryClass::Suture;
                    else if (leftCont != rightCont) ek.boundary = BoundaryClass::PassiveMargin;
                } else if ((ek.boundary == BoundaryClass::Rift || ek.boundary == BoundaryClass::None) && leftCont != rightCont) {
                    ek.boundary = BoundaryClass::PassiveMargin;
                }
            }
        }
    };
    if (workers && int(nEdges) >= 8192) workers->parallelFor(int(nEdges), updateEdges, 4096);
    else updateEdges(0, int(nEdges));

    syncAdvectedFaultsFromEdges(ctx, dt, edgeActiveMask, workers);

    const bool hasSed = ctx.crust.sediment.size() == nCells;
    const bool hasBSed = ctx.crust.basaltSediment.size() == nCells;
    const bool hasGeotherm = ctx.crust.geotherm.size() == nCells;
    const auto updateCells = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const std::size_t idx = std::size_t(i);
            auto& cell = fabric.cells[idx];
            const double magma = ctx.crust.magmaShare.size() == nCells ? double(ctx.crust.magmaShare[idx]) : 0.0;
            if (lithosphereDepthAt(ctx.lid, ctx.lithosphereM, idx) <= 0.0 || magma >= 1.0) { cell = {}; continue; }
            const geometry::Vec3 u = grid.centre[idx];
            const uint8_t deg = grid.degree[idx];
            double cellThrust = 0.0, cellNormal = 0.0, cellStrike = 0.0, slipSum = 0.0;
            bool activeClosing = false, activeOpening = false, activeTransform = false, passiveOceanNb = false;
            NematicTensor qNew{};
            BoundaryClass bestActiveBnd = BoundaryClass::None, bestFossilBnd = BoundaryClass::None;
            double bestActiveWeight = 0.0, bestFossilWeight = 0.0;
            geometry::Vec3 tiltStrike{};
            for (uint8_t k = 0; k < deg; ++k) {
                const std::size_t ei = std::size_t(grid.cellEdges[idx][k]);
                const auto& edge = grid.edges[ei];
                const auto& ek = fabric.edges[ei];
                const auto& ed = edgeDelta[ei];
                const double eSlip = ed.thrustM + ed.normalM + ed.strikeAbsM;
                if (eSlip > 0.0) {
                    cellThrust += 0.5 * ed.thrustM;
                    cellNormal += 0.5 * ed.normalM;
                    cellStrike += 0.5 * ed.strikeAbsM;
                    const geometry::Vec3 mid = normalized(grid.centre[std::size_t(edge.left)] + grid.centre[std::size_t(edge.right)]);
                    const geometry::Vec3 strikeAtCell = parallelTransportTangentS2(normalized(cross(mid, edge.normal)), mid, u);
                    qNew = addNematic(qNew, nematicOuter(strikeAtCell, eSlip));
                    slipSum += eSlip;
                    const double edgeGain = -core::exact::expm1(-eSlip / FabricSaturationSlipM);
                    recordEdgeDeformationFamily(cell, u, strikeAtCell, ek.boundary,
                                                ek.hangingWallSign < 0 ? -1.0f : 1.0f, edgeGain, ctx.ageYears);
                    if (ek.boundary != BoundaryClass::None && eSlip > bestActiveWeight) {
                        bestActiveWeight = eSlip;
                        bestActiveBnd = ek.boundary;
                        tiltStrike = strikeAtCell;
                    }
                }
                activeClosing |= (ed.activeFlags & 1u) != 0u;
                activeOpening |= (ed.activeFlags & 2u) != 0u;
                activeTransform |= (ed.activeFlags & 4u) != 0u;
                if (ek.boundary == BoundaryClass::PassiveMargin) passiveOceanNb = true;
                if (ek.boundary != BoundaryClass::None) {
                    const double wFossil = std::max(std::abs(double(ek.cumulativeThrowM)),
                                                    double(ek.cumulativeThrustM) + double(ek.cumulativeNormalM))
                        + std::max(std::abs(double(ek.cumulativeStrikeSlipM)), double(ek.cumulativeStrikeSlipAbsM)) + 1.0;
                    if (wFossil > bestFossilWeight) { bestFossilWeight = wFossil; bestFossilBnd = ek.boundary; }
                }
            }
            if (slipSum > 0.0) {
                cell.cumulativeThrustM += float(cellThrust);
                cell.cumulativeNormalM += float(cellNormal);
                cell.cumulativeStrikeSlipM += float(cellStrike);
                const double dBurialM = ThrustThrowRatio * cellThrust;
                const double dUnroofM = NormalThrowRatio * cellNormal;
                cell.currentBurialM = float(std::max(0.0, double(cell.currentBurialM) + dBurialM - dUnroofM));
                cell.peakBurialM = std::max(cell.peakBurialM, cell.currentBurialM);
                cell.cumulativeExhumationM += float(dUnroofM);
                const double gain = -core::exact::expm1(-slipSum / FabricSaturationSlipM);
                const NematicTensor qOld = nematicOuter(cell.principalAxis, double(cell.anisotropy) * (1.0 - gain));
                decomposeTangentNematic(addNematic(qOld, scaleNematic(qNew, gain / slipSum)), u, 1.0, cell.principalAxis, cell.anisotropy);
            }
            const double area = grid.area[idx];
            const double sedSolidM = area > 0.0
                ? ((hasSed ? ctx.crust.sediment[idx] : 0.0) + (hasBSed ? ctx.crust.basaltSediment[idx] : 0.0)) / area : 0.0;
            if (sedSolidM > double(cell.currentBurialM)) cell.currentBurialM = float(sedSolidM);
            cell.peakBurialM = std::max(cell.peakBurialM, cell.currentBurialM);
            const double geotherm = (hasGeotherm && ctx.crust.geotherm[idx] > 0.0f) ? double(ctx.crust.geotherm[idx]) : 0.025;
            const bool hasSurfWater = (ctx.ocean.marineCellM3.size() == nCells) || (hasElev && ctx.ocean.marineCellM3.empty());
            const double topP = std::max(0.0, hasSurfWater
                ? ocean::surfaceOverburden(ctx.surfacePressurePa, ctx.ocean, grid.area, ctx.elevation, ctx.freshwaterCellM3, ctx.freshwaterLevel, idx)
                : ctx.surfacePressurePa);
            const double curP = topP + petrology::FelsicDensity * physics::Gravity * double(cell.currentBurialM);
            const double curT = std::max(150.0, ctx.surfaceKelvin) + geotherm * double(cell.currentBurialM);
            cell.peakPressurePa = std::max(cell.peakPressurePa, float(curP));
            cell.peakTempK = std::max(cell.peakTempK, float(curT));
            // Bedding dip tilt across a ~100 km fold-belt ramp (Suppe 1983), independent of mesh spacing.
            constexpr double FoldBeltRampWidthM = 100'000.0;
            const double tiltRad = (cellThrust + cellNormal) > 0.0
                ? std::clamp((cellThrust + 0.5 * cellNormal) / FoldBeltRampWidthM, 0.0, 0.35) : 0.0;
            const double poreWaterM = (!ctx.crust.alteredCrust.empty() && area > 0.0)
                ? std::max(0.0, ctx.crust.alteredCrust[idx].sedimentPoreWater / area) : 0.0;
            updateStratigraphicBurialAndDiagenesis(cell, ctx.surfaceKelvin, geotherm, topP, tiltRad, tiltStrike, dt, 0.0, poreWaterM);
            const double felM = (hasFelsic && area > 0.0) ? (ctx.crust.felsic[idx] / area) : 0.0;
            const double dmg = ctx.tectonics.damage.size() == nCells ? double(ctx.tectonics.damage[idx]) : 0.0;
            const double lidM = ctx.lid.solidLid.size() == nCells ? double(ctx.lid.solidLid[idx]) : 0.0;
            const bool qualifiesPa = qualifiesForPullApartBasin(lidM, felM, dmg);
            const auto gatePa = [&](BoundaryClass b) { return (b == BoundaryClass::PullApart && !qualifiesPa) ? BoundaryClass::Transform : b; };
            if (bestActiveBnd != BoundaryClass::None) cell.boundary = gatePa(bestActiveBnd);
            else if (cell.boundary == BoundaryClass::None && bestFossilBnd != BoundaryClass::None) cell.boundary = gatePa(bestFossilBnd);
            else if (cell.boundary == BoundaryClass::ActiveTrench && bestFossilBnd == BoundaryClass::Suture) cell.boundary = BoundaryClass::Suture;
            if (ctx.lid.shearRate.size() == nCells && ctx.lid.divergence.size() == nCells
                && pullApartBasinIntensity(lidM, felM, dmg, double(ctx.lid.shearRate[idx]), double(ctx.lid.divergence[idx])) > 0.0)
                cell.boundary = BoundaryClass::PullApart;
            classifyCellRegimeBasementAndFacies(ctx, idx, dt, jamM, activeClosing, activeOpening, activeTransform, passiveOceanNb,
                                                gatePa(bestActiveBnd != BoundaryClass::None ? bestActiveBnd : bestFossilBnd), cell);
        }
    };
    if (workers && grid.cells >= 2048) workers->parallelFor(grid.cells, updateCells, 512);
    else updateCells(0, grid.cells);
}

} // namespace derivean::tectonics
