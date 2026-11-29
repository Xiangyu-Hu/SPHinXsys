/** C0: vacuum A_src algebraic split. C1: Biot–Savart A_src (TEAM7_C1_BS_ASRC=1). */
#include "electromagnetic_dynamics/diagnostics/aphi_team7_source_induction_split_c1_helpers.h"

#include <iostream>

using namespace SPH;
using namespace SPH::electromagnetics::test;

int main(int ac, char *av[])
{
    static constexpr const char *k_test_name = "test_3d_aphi_ck_team7_native_source_induction_c0";
    if (parseTeam7EnvString("TEAM7_C1_BS_ASRC", "0") == "1")
    {
        const std::string report_dir = "team7_native_source_induction_c1_report";
        const Team7C1SplitSummary summary = runTeam7NativeC1BsSourceInductionSplit(ac, av, report_dir);
        const bool passed = summary.split_solver_ok && summary.split_total_resid_over_rhs < Real(0.05);
        std::cout << k_test_name << "_c1"
                  << " split_solver_ok=" << (summary.split_solver_ok ? 1 : 0)
                  << " total_resid/rhs=" << summary.split_total_resid_over_rhs
                  << " four_max=" << summary.four_max
                  << " final_passed=" << (passed ? 1 : 0) << std::endl;
        return passed ? 0 : 1;
    }

    const std::string report_dir = "team7_native_source_induction_c0_report";
    const Team7C0SplitSummary summary = runTeam7NativeC0SourceInductionSplit(ac, av, report_dir);
    const bool passed = summary.vacuum_algebraic_ok && summary.algebraic_equivalence_ok;

    std::cout << k_test_name
              << " vacuum_algebraic_ok=" << (summary.vacuum_algebraic_ok ? 1 : 0)
              << " algebraic_equivalence_ok=" << (summary.algebraic_equivalence_ok ? 1 : 0)
              << " split_max_rel=" << summary.a1_split_four_max
              << " mono_max_rel=" << summary.a1_mono_four_max
              << " final_passed=" << (passed ? 1 : 0) << std::endl;
    return passed ? 0 : 1;
}
