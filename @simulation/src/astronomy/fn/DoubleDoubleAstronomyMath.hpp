#pragma once

#include "astronomy/schema/DoubleDoubleValue.hpp"
#include "double-double/fn/DoubleDoubleOperations.hpp"

namespace derivean::simulation::astronomy {

using doubleDouble::addDoubleDouble;
using doubleDouble::clampDoubleDouble;
using doubleDouble::compareDoubleDouble;
using doubleDouble::computeIntegerPowerThirteenDoubleDouble;
using doubleDouble::computeSquareRootDoubleDouble;
using doubleDouble::computeThirteenthRootDoubleDouble;
using doubleDouble::convertWrappedAngleToMinusPiPiDouble;
using doubleDouble::divideDoubleDouble;
using doubleDouble::makeDoubleDouble;
using doubleDouble::makeDoubleDoubleFromProduct;
using doubleDouble::makeDoubleDoubleFromSum;
using doubleDouble::maximumDoubleDouble;
using doubleDouble::minimumDoubleDouble;
using doubleDouble::multiplyDoubleDouble;
using doubleDouble::negateDoubleDouble;
using doubleDouble::subtractDoubleDouble;
using doubleDouble::toDoubleValue;
using doubleDouble::twoPiDoubleDouble;
using doubleDouble::wrapAngleToMinusPiPiDoubleDouble;
using doubleDouble::wrapRevolutionsToMinusPiPiDoubleDouble;

} // namespace derivean::simulation::astronomy
