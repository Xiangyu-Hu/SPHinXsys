/**
 * @file electromagnetic_ophelie_buoyancy_models.h
 * @brief Named buoyancy slots for client NC secondary development.
 *
 *   boussinesq  — built-in linear Boussinesq (product default when buoyancy on)
 *   none        — no buoyancy ForcePrior (gravity only)
 *   custom      — UserBuoyancyForceCK in electromagnetic_ophelie_user_buoyancy.h
 */
#ifndef ELECTROMAGNETIC_OPHELIE_BUOYANCY_MODELS_H
#define ELECTROMAGNETIC_OPHELIE_BUOYANCY_MODELS_H

#include "electromagnetic_ophelie_user_buoyancy.h"

#include <cctype>
#include <string>

namespace SPH
{
namespace electromagnetics
{
namespace ophelie
{

enum class OphelieBuoyancyModelId
{
    Boussinesq = 0,
    None = 1,
    Custom = 2
};

inline std::string ophelieBuoyancyModelName(OphelieBuoyancyModelId id)
{
    switch (id)
    {
    case OphelieBuoyancyModelId::None:
        return "none";
    case OphelieBuoyancyModelId::Custom:
        return "custom";
    case OphelieBuoyancyModelId::Boussinesq:
    default:
        return "boussinesq";
    }
}

inline bool parseOphelieBuoyancyModel(const std::string &raw, OphelieBuoyancyModelId &out)
{
    std::string s;
    s.reserve(raw.size());
    for (char c : raw)
        s.push_back(static_cast<char>(std::tolower(static_cast<unsigned char>(c))));
    if (s == "boussinesq" || s == "linear" || s == "default")
    {
        out = OphelieBuoyancyModelId::Boussinesq;
        return true;
    }
    if (s == "none" || s == "off" || s == "disabled" || s == "zero")
    {
        out = OphelieBuoyancyModelId::None;
        return true;
    }
    if (s == "custom" || s == "user" || s == "secondary")
    {
        out = OphelieBuoyancyModelId::Custom;
        return true;
    }
    return false;
}

} // namespace ophelie
} // namespace electromagnetics
} // namespace SPH

#endif // ELECTROMAGNETIC_OPHELIE_BUOYANCY_MODELS_H
