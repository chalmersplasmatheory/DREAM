#pragma once
#include "DREAM/Equations/KnockOnFieldDistribution.hpp"
#include "DREAM/Equations/KnockOnUtilities.hpp"
#include "SharedMollerCDF.hpp"
#include <memory>

namespace DREAM::KnockOnUtilities {
    // Lives only during BuildPitchTable. The incident coordinate uses compact
    // columns, the target coordinate native row numbers, including void rows.
    struct SharedTable {
        ko::Field field;
        ko::Plan plan;
        ko::Engine engine;
        SharedTable(ko::Field f, const ko::Grid &in, const ko::Grid &out)
            : field(std::move(f)), plan(in, out), engine(plan, field) {}
        SharedTable(const SharedTable &) = delete;
        SharedTable &operator=(const SharedTable &) = delete;
    };
    std::unique_ptr<SharedTable> TrySharedTable(
        len_t ir, const FVM::Grid *target, const FVM::Grid *primary,
        const FieldDistribution &field, const std::vector<len_t> &incidentPitch, bool timing
    );
}
