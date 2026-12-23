
#include "io_environment.h"

#include "parameterization.h"
#include "spdlog/sinks/null_sink.h"
#include "spdlog/sinks/rotating_file_sink.h"

namespace SPH
{
//=============================================================================================//
IOEnvironment::~IOEnvironment() = default;
//=============================================================================================//
IOEnvironment::IOEnvironment()
    : input_folder_("./input"), output_folder_("./output"),
      restart_folder_("./restart"), reload_folder_("./reload"),
      output_folder_ready_(false)
{
}
//=============================================================================================//
IOEnvironment::IOEnvironment(const fs::path &output_root, bool keep_existing,
                             bool create_restart_and_reload)
    : input_folder_("./input"),
      output_folder_((output_root / "output").string()),
      restart_folder_((output_root / "restart").string()),
      reload_folder_((output_root / "reload").string())
{
    if (!fs::exists(output_root))
    {
        fs::create_directories(output_root);
    }
    if (!keep_existing && fs::exists(output_folder_))
    {
        fs::remove_all(output_folder_);
    }
    setOutputFolder(output_folder_);

    if (create_restart_and_reload)
    {
        if (!keep_existing && fs::exists(restart_folder_))
        {
            fs::remove_all(restart_folder_);
        }
        if (!fs::exists(restart_folder_))
        {
            fs::create_directory(restart_folder_);
        }

        if (!keep_existing && fs::exists(reload_folder_))
        {
            fs::remove_all(reload_folder_);
        }
        if (!fs::exists(reload_folder_))
        {
            fs::create_directory(reload_folder_);
        }
    }
}
//=================================================================================================//
void IOEnvironment::ensureFolder(const std::string &folder_name)
{
    if (!fs::exists(folder_name))
    {
        fs::create_directories(folder_name);
    }
}
//=================================================================================================//
std::string IOEnvironment::OutputFolder() const
{
    if (!output_folder_ready_)
    {
        setOutputFolder(output_folder_);
    }
    return output_folder_;
}
//=================================================================================================//
std::string IOEnvironment::RestartFolder() const
{
    ensureFolder(restart_folder_);
    return restart_folder_;
}
//=================================================================================================//
std::string IOEnvironment::ReloadFolder() const
{
    ensureFolder(reload_folder_);
    return reload_folder_;
}
//=================================================================================================//
void IOEnvironment::setOutputFolder(const std::string &folder_name) const
{
    if (!fs::exists(folder_name))
    {
        fs::create_directories(folder_name);
    }
    else if (!fs::is_empty(folder_name))
    {
        std::string backup_folder = folder_name + "_backup";
        fs::path output_dir = output_folder_;
        fs::path backup_dir = backup_folder;
        if (fs::exists(backup_dir))
        {
            fs::remove_all(backup_dir);
        }
        fs::rename(output_dir, backup_dir);
        std::cout << "Moved existing output to: " << backup_dir << std::endl;
        fs::create_directories(folder_name);
    }
    output_folder_ready_ = true;
}
//=================================================================================================//
void IOEnvironment::resetForRestart()
{
    fs::remove_all(restart_folder_);
    fs::create_directory(restart_folder_);
}
//=================================================================================================//
void IOEnvironment::reinitializeReloadFolder()
{
    fs::remove_all(reload_folder_);
    fs::create_directory(reload_folder_);
}
//=================================================================================================//
void IOEnvironment::appendOutputFolder(const std::string &append_name)
{
    output_folder_ += "_" + append_name;
    if (!fs::exists(output_folder_))
    {
        fs::create_directory(output_folder_);
    }
    else
    {
        fs::remove_all(output_folder_);
        fs::create_directory(output_folder_);
    }
}
//=================================================================================================//
void IOEnvironment::resetOutputFolder(const std::string &new_name, bool keep_existing)
{
    if (fs::exists(output_folder_) && !keep_existing)
    {
        fs::remove_all(output_folder_);
    }

    output_folder_ = new_name;
    setOutputFolder(output_folder_);
}
//=================================================================================================//
void IOEnvironment::resetRestartFolder(const std::string &new_name, bool keep_existing)
{
    if (fs::exists(restart_folder_) && !keep_existing)
    {
        fs::remove_all(restart_folder_);
    }

    restart_folder_ = new_name;
    if (!fs::exists(restart_folder_))
    {
        fs::create_directory(restart_folder_);
    }
}
//=================================================================================================//
void IOEnvironment::resetReloadFolder(const std::string &new_name, bool keep_existing)
{
    if (fs::exists(reload_folder_) && !keep_existing)
    {
        fs::remove_all(reload_folder_);
    }

    reload_folder_ = new_name;
    if (!fs::exists(reload_folder_))
    {
        fs::create_directory(reload_folder_);
    }
}
//=================================================================================================//
void IOEnvironment::resetInputFolder(const std::string &new_name, bool keep_existing)
{
    if (fs::exists(input_folder_) && !keep_existing)
    {
        fs::remove_all(input_folder_);
    }

    input_folder_ = new_name;
    if (!fs::exists(input_folder_))
    {
        fs::create_directory(input_folder_);
    }
}
//=============================================================================================//
ParameterizationIO *IOEnvironment::defineParameterizationIO()
{
    return parameterization_io_keeper_.createPtr<ParameterizationIO>(input_folder_);
}
//=============================================================================================//
namespace IO
{
//=============================================================================================//
SharedPtr<IOEnvironment> io_environment; // Global pointer to the IO environment
//=============================================================================================//
IOEnvironment &initEnvironment()
{
    if (!io_environment)
    {
        io_environment = makeShared<IOEnvironment>();
    }
    return *io_environment.get();
}
//=============================================================================================//
IOEnvironment &initEnvironment(const fs::path &output_root, bool keep_existing,
                               bool create_restart_and_reload)
{
    if (!io_environment)
    {
        io_environment = makeShared<IOEnvironment>(
            output_root, keep_existing, create_restart_and_reload);
    }
    else
    {
        if (!fs::exists(output_root))
        {
            fs::create_directories(output_root);
        }
        io_environment->resetOutputFolder((output_root / "output").string(), keep_existing);
        if (create_restart_and_reload)
        {
            io_environment->resetRestartFolder((output_root / "restart").string(), keep_existing);
            io_environment->resetReloadFolder((output_root / "reload").string(), keep_existing);
        }
    }
    return *io_environment.get();
}
//=============================================================================================//
IOEnvironment &getEnvironment()
{
    if (!io_environment)
    {
        throw std::runtime_error("IOEnvironment not initialized. Call IO::initEnvironment() first.");
    }
    return *io_environment.get();
}
//=================================================================================================//
std::shared_ptr<spdlog::logger> logger; // Global logger pointer
std::string current_log_file_path;
//=================================================================================================//
bool hasLogger()
{
    return logger != nullptr;
}
//=================================================================================================//
std::shared_ptr<spdlog::logger> resetLogger(const fs::path &log_file_path, bool enable_file_sink)
{
    const std::string target_path = enable_file_sink ? log_file_path.string() : std::string();
    if (logger && current_log_file_path == target_path)
    {
        return logger;
    }

    if (enable_file_sink)
    {
        const fs::path parent = log_file_path.parent_path();
        if (!parent.empty() && !fs::exists(parent))
        {
            fs::create_directories(parent);
        }
    }

    auto make_sink = [&]() -> spdlog::sink_ptr {
        if (!enable_file_sink)
        {
            return std::make_shared<spdlog::sinks::null_sink_mt>();
        }
        // Create a file rotating logger with 5 MB size max and 3 rotated files
        constexpr size_t max_size = 1048576 * 5;
        constexpr size_t max_files = 3;
        return std::make_shared<spdlog::sinks::rotating_file_sink_mt>(
            target_path, max_size, max_files);
    };

    if (!logger)
    {
        logger = std::make_shared<spdlog::logger>("sphinxsys_logger", make_sink());
        logger->flush_on(spdlog::level::info);                          // Flush logs on info level
        logger->set_pattern("[%Y-%m-%d %H:%M:%S] [%l] [thread %t] %v"); // Set the log format
        spdlog::register_logger(logger);
        spdlog::set_default_logger(logger);             // Set the default logger to the created logger
        spdlog::flush_every(std::chrono::seconds(1));   // Flush logs every second
    }
    else
    {
        logger->flush();
        logger->sinks() = {make_sink()};
        logger->flush_on(spdlog::level::info);
        logger->set_pattern("[%Y-%m-%d %H:%M:%S] [%l] [thread %t] %v");
    }

    current_log_file_path = target_path;
    return logger;
}
//=================================================================================================//
std::shared_ptr<spdlog::logger> initLogger()
{
    if (!logger) // Create a logger with a file sink
    {
        return resetLogger("sphinxsys.log", true);
    }
    return logger;
}
//=================================================================================================//
void setLogLevel(int log_level)
{
    const auto level = static_cast<spdlog::level::level_enum>(log_level);
    spdlog::set_level(level);
    if (logger)
    {
        logger->set_level(level);
    }
}
//=================================================================================================//
std::shared_ptr<spdlog::logger> getLogger()
{
    if (!logger)
    {
        throw std::runtime_error("Logger not initialized. Call IO::initLogger() first.");
    }
    return logger;
}
//=================================================================================================//
} // namespace IO
//=================================================================================================//
} // namespace SPH
