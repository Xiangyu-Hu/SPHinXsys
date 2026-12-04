/**
 * @file electromagnetic_ophelie_paddle_constitutive.h
 * @brief Named paddle constitutive slots for elastic client stirring.
 *
 *   neo_hookean — built-in NeoHookeanSolid (default elastic)
 *   custom      — OphelieUserPaddleSolid (electromagnetic_ophelie_user_solid.h)
 */
#ifndef ELECTROMAGNETIC_OPHELIE_PADDLE_CONSTITUTIVE_H
#define ELECTROMAGNETIC_OPHELIE_PADDLE_CONSTITUTIVE_H

#include "electromagnetic_ophelie_user_solid.h"

#include <cctype>
#include <string>

namespace SPH
{
namespace electromagnetics
{
namespace ophelie
{

enum class OpheliePaddleConstitutiveId
{
    NeoHookean = 0,
    Custom = 1
};

inline std::string opheliePaddleConstitutiveName(OpheliePaddleConstitutiveId id)
{
    switch (id)
    {
    case OpheliePaddleConstitutiveId::Custom:
        return "custom";
    case OpheliePaddleConstitutiveId::NeoHookean:
    default:
        return "neo_hookean";
    }
}

inline bool parseOpheliePaddleConstitutive(const std::string &raw, OpheliePaddleConstitutiveId &out)
{
    std::string s;
    s.reserve(raw.size());
    for (char c : raw)
        s.push_back(static_cast<char>(std::tolower(static_cast<unsigned char>(c))));
    if (s == "neo_hookean" || s == "neohookean" || s == "default")
    {
        out = OpheliePaddleConstitutiveId::NeoHookean;
        return true;
    }
    if (s == "custom" || s == "user" || s == "secondary")
    {
        out = OpheliePaddleConstitutiveId::Custom;
        return true;
    }
    return false;
}

} // namespace ophelie
} // namespace electromagnetics
} // namespace SPH

#endif // ELECTROMAGNETIC_OPHELIE_PADDLE_CONSTITUTIVE_H
