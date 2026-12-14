#pragma once

#include "ProfileRepresentation.hpp"

namespace derivean::engine::test::spatialAccuracy {

void timeProfileQueries(const char* fixture, const ProfileConstant& aligned, const ProfileConstant& uneven,
                        const ProfileLinear& linear, const ProfileHybrid& hybrid);

} // namespace derivean::engine::test::spatialAccuracy
