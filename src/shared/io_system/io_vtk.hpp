#ifndef IO_VTK_HPP
#define IO_VTK_HPP

#include "io_vtk.h"

#include "sphinxsys_bitmask.h"
#include "vector_functions.h"

namespace SPH
{
//=============================================================================================//
template <typename OutStreamType>
void BodyStatesRecordingToVtp::writeParticlesToVtk(OutStreamType &output_stream, BaseParticles &particles)
{
    size_t total_real_particles = particles.TotalRealParticles();
    DiscreteVariables &variables_to_write = particles.ParticleAttributesToWrite();

    // write sorted particles ID
    output_stream
        << "    <DataArray Name=\"SortedParticle_ID\" type=\"Int32\" format=\"ascii\">\n";
    output_stream << "    ";
    for (size_t i = 0; i != total_real_particles; ++i)
    {
        output_stream << i << " ";
    }
    output_stream << std::endl;
    output_stream << "    </DataArray>\n";

    // write particle IDs
    constexpr int type_index_UnsignedInt = DataTypeIndex<UnsignedInt>::value;
    for (DiscreteVariable<UnsignedInt> *variable : std::get<type_index_UnsignedInt>(variables_to_write))
    {
        UnsignedInt *data_field = variable->Data();
        output_stream << "    <DataArray Name=\"" << variable->Name() << "\" type=\"Int32\" format=\"ascii\">\n";
        output_stream << "    ";
        for (size_t i = 0; i != total_real_particles; ++i)
        {
            output_stream << std::fixed << std::setprecision(9) << data_field[i] << " ";
        }
        output_stream << std::endl;
        output_stream << "    </DataArray>\n";
    }

    // write integers
    constexpr int type_index_int = DataTypeIndex<int>::value;
    for (DiscreteVariable<int> *variable : std::get<type_index_int>(variables_to_write))
    {
        int *data_field = variable->Data();
        output_stream << "    <DataArray Name=\"" << variable->Name() << "\" type=\"Int32\" format=\"ascii\">\n";
        output_stream << "    ";
        for (size_t i = 0; i != total_real_particles; ++i)
        {
            output_stream << std::fixed << std::setprecision(9) << data_field[i] << " ";
        }
        output_stream << std::endl;
        output_stream << "    </DataArray>\n";
    }

    // write particle groups
    auto &group_manager = particles.getParticleGroupManager();
    StdVec<std::string> &group_names = particles.ParticleGroupsToWrite();
    for (auto group_name : group_names)
    {
        auto mask_kernel = GroupManager::MaskKernel(seq, group_manager, group_manager.getGroupMask(group_name));
        output_stream << "    <DataArray Name=\"" << group_name << "\" type=\"Int32\" format=\"ascii\">\n";
        output_stream << "    ";
        for (size_t i = 0; i != total_real_particles; ++i)
        {
            int group_value = mask_kernel.check(i) ? 1 : 0;
            output_stream << std::fixed << std::setprecision(9) << group_value << " ";
        }
        output_stream << std::endl;
        output_stream << "    </DataArray>\n";
    }

    // write scalars
    constexpr int type_index_Real = DataTypeIndex<Real>::value;
    for (DiscreteVariable<Real> *variable : std::get<type_index_Real>(variables_to_write))
    {
        for (UnsignedInt k = 0; k != variable->getWidth(); ++k)
        {
            std::string name = variable->Name() + variable->getEntryName(k);
            output_stream << "    <DataArray Name=\"" << name << "\" type=\"Float32\" format=\"ascii\">\n";
            output_stream << "    ";
            for (size_t i = 0; i != total_real_particles; ++i)
            {
                output_stream << std::fixed << std::setprecision(9) << variable->getEntryValueWithScalingRef(i, k) << " ";
            }
            output_stream << std::endl;
            output_stream << "    </DataArray>\n";
        }
    }

    // write vectors
    constexpr int type_index_Vecd = DataTypeIndex<Vecd>::value;
    for (DiscreteVariable<Vecd> *variable : std::get<type_index_Vecd>(variables_to_write))
    {
        for (UnsignedInt k = 0; k != variable->getWidth(); ++k)
        {
            std::string name = variable->Name() + variable->getEntryName(k);
            output_stream << "    <DataArray Name=\"" << name << "\" type=\"Float32\"  NumberOfComponents=\"3\" format=\"ascii\">\n";
            output_stream << "    ";
            for (size_t i = 0; i != total_real_particles; ++i)
            {
                Vec3d vector_value = upgradeToVec3d(variable->getEntryValueWithScalingRef(i, k));
                output_stream << std::fixed << std::setprecision(9) << vector_value[0] << " " << vector_value[1] << " " << vector_value[2] << " ";
            }
            output_stream << std::endl;
            output_stream << "    </DataArray>\n";
        }
    }

    // write matrices
    constexpr int type_index_Matd = DataTypeIndex<Matd>::value;
    for (DiscreteVariable<Matd> *variable : std::get<type_index_Matd>(variables_to_write))
    {
        output_stream << "    <DataArray Name=\"" << variable->Name() << "\" type=\"Float32\"  NumberOfComponents=\"9\" format=\"ascii\">\n";
        output_stream << "    ";
        for (size_t i = 0; i != total_real_particles; ++i)
        {
            Mat3d matrix_value = upgradeToMat3d(variable->getValueWithScalingRef(i));
            for (int k = 0; k != 3; ++k)
            {
                Vec3d col_vector = matrix_value.col(k);
                output_stream << std::fixed << std::setprecision(9) << col_vector[0] << " " << col_vector[1] << " " << col_vector[2] << " ";
            }
        }
        output_stream << std::endl;
        output_stream << "    </DataArray>\n";
    }
}
//=============================================================================================//
} // namespace SPH
#endif // IO_VTK_HPP