/* ------------------------------------------------------------------------- *
 *                                SPHinXsys                                  *
 * ------------------------------------------------------------------------- *
 * SPHinXsys (pronunciation: s'finksis) is an acronym from Smoothed Particle *
 * Hydrodynamics for industrial compleX systems. It provides C++ APIs for    *
 * physical accurate simulation and aims to model coupled industrial dynamic *
 * systems including fluid, solid, multi-body dynamics and beyond with SPH   *
 * (smoothed particle hydrodynamics), a meshless computational method using  *
 * particle discretization.                                                  *
 *                                                                           *
 * SPHinXsys is partially funded by German Research Foundation               *
 * (Deutsche Forschungsgemeinschaft) DFG HU1527/6-1, HU1527/10-1,            *
 *  HU1527/12-1 and HU1527/12-4.                                             *
 *                                                                           *
 * Portions copyright (c) 2017-2025 Technical University of Munich and       *
 * the authors' affiliations.                                                *
 *                                                                           *
 * Licensed under the Apache License, Version 2.0 (the "License"); you may   *
 * not use this file except in compliance with the License. You may obtain a *
 * copy of the License at http://www.apache.org/licenses/LICENSE-2.0.        *
 *                                                                           *
 * ------------------------------------------------------------------------- */
/**
 * @file 	io_environment.h
 * @brief 	environment for IO.
 * @author	Xiangyu Hu
 */

#ifndef IO_ENVIRONMENT_H
#define IO_ENVIRONMENT_H

#include "ownership.h"

#include <spdlog/spdlog.h>

#include <filesystem>
#include <fstream>
#include <iomanip>
#include <memory>
#include <sstream>
namespace fs = std::filesystem;

namespace SPH
{
class SPHSystem;
class ParameterizationIO;

/**
 * @class IOEnvironment
 * @brief The base class which defines folders for output,
 * restart and particle reload folders.
 */
class IOEnvironment
{
  private:
    UniquePtrKeeper<ParameterizationIO> parameterization_io_keeper_;

  public:
    explicit IOEnvironment();
    explicit IOEnvironment(const fs::path &output_root, bool keep_existing = true,
                           bool create_restart_and_reload = true);
    virtual ~IOEnvironment();
    void resetForRestart();
    ParameterizationIO *defineParameterizationIO();
    void appendOutputFolder(const std::string &append_name);
    void resetOutputFolder(const std::string &new_name, bool keep_existing = false);
    void resetRestartFolder(const std::string &new_name, bool keep_existing = false);
    void resetReloadFolder(const std::string &new_name, bool keep_existing = false);
    void resetInputFolder(const std::string &new_name, bool keep_existing = false);
    void reinitializeReloadFolder();


    std::string InputFolder() const { return input_folder_; }
    std::string OutputFolder() const;
    std::string RestartFolder() const;
    std::string ReloadFolder() const;

  protected:
    std::string input_folder_;
    std::string output_folder_;
    std::string restart_folder_;
    std::string reload_folder_;
    mutable bool output_folder_ready_{false};

    void setOutputFolder(const std::string &folder_name) const;
    static void ensureFolder(const std::string &folder_name);
};

namespace IO
{
IOEnvironment &initEnvironment();
IOEnvironment &initEnvironment(const fs::path &output_root, bool keep_existing = true,
                               bool create_restart_and_reload = true);
IOEnvironment &getEnvironment();
bool hasLogger();
std::shared_ptr<spdlog::logger> initLogger(); // Call once at startup
std::shared_ptr<spdlog::logger> resetLogger(const fs::path &log_file_path,
                                            bool enable_file_sink = true);
void setLogLevel(int log_level);
std::shared_ptr<spdlog::logger> getLogger(); // Access logger
} // namespace IO

} // namespace SPH
#endif // IO_ENVIRONMENT_H
