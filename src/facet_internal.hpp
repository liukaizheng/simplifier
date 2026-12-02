#pragma once
#include "facet_paint.hpp"

namespace fm::paint {
using Weights = std::array<double, 3>;
inline constexpr std::array<Weights, 3> corners{
    {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
// Null for a complete, positively wound, watertight painter V1 partition.
const char* subdivision_error(const Subdivision& s);
void validate_project(const FacetProject& p);
} // namespace fm::paint
