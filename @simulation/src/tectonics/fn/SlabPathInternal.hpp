#pragma once

#include "tectonics/type/SlabPath.hpp"

namespace derivean::tectonics {

void addSlabMaterial(SlabPathMaterial& sum, const SlabPathMaterial& addition);
void appendSlabIntake(SlabPath& path, double lengthM, const SlabPathIntake& intake, double arcPathM);
SlabPathIntake takeSlabPortion(SlabPathIntake& intake, double share);
bool evolveSlabWaterAndHeat(SlabPathIntake& intake, double years, double ambientKelvin,
                            double oldNearM, double oldFarM, double newNearM, double newFarM,
                            double descent);
double projectedStalledBasaltKelvin(const SlabPathIntake& intake, double years, double ambientKelvin);
double attachedSlabExcess(const SlabPathIntake& intake, double nearM, double farM, double descent);

} // namespace derivean::tectonics
