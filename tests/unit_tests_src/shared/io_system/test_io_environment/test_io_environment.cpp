#include "io_environment.h"

#include <gtest/gtest.h>

#include <atomic>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>

namespace
{
namespace fs = std::filesystem;

fs::path uniqueTestRoot()
{
    static std::atomic<unsigned int> sequence{0};
    const auto timestamp = std::chrono::steady_clock::now().time_since_epoch().count();
    return fs::temp_directory_path() /
           ("sphinxsys_io_environment_" + std::to_string(timestamp) + "_" +
            std::to_string(sequence++));
}

void writeFile(const fs::path &path, const std::string &contents = "test")
{
    fs::create_directories(path.parent_path());
    std::ofstream output(path);
    ASSERT_TRUE(output.good()) << "Could not create " << path;
    output << contents;
}

class ScopedCurrentPath
{
  public:
    explicit ScopedCurrentPath(const fs::path &path)
        : previous_path_(fs::current_path())
    {
        fs::current_path(path);
    }

    ~ScopedCurrentPath()
    {
        std::error_code error;
        fs::current_path(previous_path_, error);
        EXPECT_FALSE(error) << "Could not restore working directory: " << error.message();
    }

  private:
    fs::path previous_path_;
};

class IOEnvironmentTest : public testing::Test
{
  protected:
    void SetUp() override
    {
        root_ = uniqueTestRoot();
    }

    void TearDown() override
    {
        std::error_code error;
        fs::remove_all(root_, error);
        EXPECT_FALSE(error) << "Could not remove test directory " << root_ << ": "
                            << error.message();
    }

    fs::path root_;
};
} // namespace

TEST_F(IOEnvironmentTest, ConstructorCreatesConfiguredFolders)
{
    SPH::IOEnvironment environment(root_, true, true);

    EXPECT_TRUE(fs::is_directory(root_));
    EXPECT_TRUE(fs::is_directory(root_ / "output"));
    EXPECT_TRUE(fs::is_directory(root_ / "restart"));
    EXPECT_TRUE(fs::is_directory(root_ / "reload"));
    EXPECT_EQ(fs::path(environment.OutputFolder()), root_ / "output");
    EXPECT_EQ(fs::path(environment.RestartFolder()), root_ / "restart");
    EXPECT_EQ(fs::path(environment.ReloadFolder()), root_ / "reload");
}

TEST_F(IOEnvironmentTest, ExistingOutputIsMovedToBackup)
{
    fs::create_directories(root_ / "output");
    writeFile(root_ / "output" / "previous_frame.vtp");

    SPH::IOEnvironment environment(root_, true, false);

    EXPECT_TRUE(fs::exists(root_ / "output_backup" / "previous_frame.vtp"));
    EXPECT_TRUE(fs::is_empty(root_ / "output"));
}

TEST_F(IOEnvironmentTest, RestartAndReloadFoldersAreCreatedOnDemand)
{
    SPH::IOEnvironment environment(root_, true, false);

    EXPECT_FALSE(fs::exists(root_ / "restart"));
    EXPECT_FALSE(fs::exists(root_ / "reload"));
    EXPECT_EQ(fs::path(environment.RestartFolder()), root_ / "restart");
    EXPECT_EQ(fs::path(environment.ReloadFolder()), root_ / "reload");
    EXPECT_TRUE(fs::is_directory(root_ / "restart"));
    EXPECT_TRUE(fs::is_directory(root_ / "reload"));
}

TEST_F(IOEnvironmentTest, RestartAndReloadResetRemoveOldFiles)
{
    SPH::IOEnvironment environment(root_);
    writeFile(root_ / "restart" / "old_restart.dat");
    writeFile(root_ / "reload" / "old_reload.dat");

    environment.resetForRestart();
    environment.reinitializeReloadFolder();

    EXPECT_TRUE(fs::is_directory(root_ / "restart"));
    EXPECT_TRUE(fs::is_directory(root_ / "reload"));
    EXPECT_FALSE(fs::exists(root_ / "restart" / "old_restart.dat"));
    EXPECT_FALSE(fs::exists(root_ / "reload" / "old_reload.dat"));
}

TEST_F(IOEnvironmentTest, ResetOutputFolderSelectsNewPathAndHonorsKeepExisting)
{
    SPH::IOEnvironment environment(root_);
    writeFile(root_ / "output" / "old_output.dat");

    const fs::path replacement = root_ / "replacement_output";
    environment.resetOutputFolder(replacement.string(), true);

    EXPECT_EQ(fs::path(environment.OutputFolder()), replacement);
    EXPECT_TRUE(fs::exists(root_ / "output" / "old_output.dat"));
    EXPECT_TRUE(fs::is_directory(replacement));

    environment.resetOutputFolder((root_ / "clean_output").string(), false);
    EXPECT_FALSE(fs::exists(replacement));
    EXPECT_EQ(fs::path(environment.OutputFolder()), root_ / "clean_output");
}

TEST_F(IOEnvironmentTest, AppendOutputFolderRecreatesItsTarget)
{
    SPH::IOEnvironment environment(root_);
    const fs::path appended = root_ / "output_trial";
    writeFile(appended / "old_frame.vtp");

    environment.appendOutputFolder("trial");

    EXPECT_EQ(fs::path(environment.OutputFolder()), appended);
    EXPECT_TRUE(fs::is_directory(appended));
    EXPECT_FALSE(fs::exists(appended / "old_frame.vtp"));
}

TEST_F(IOEnvironmentTest, ResetInputFolderSelectsRequestedDirectoryAndClearsPreviousInput)
{
    const fs::path working_directory = root_ / "working";
    fs::create_directories(working_directory / "input");
    writeFile(working_directory / "input" / "old_input.dat");
    ScopedCurrentPath current_path(working_directory);

    SPH::IOEnvironment environment(root_ / "environment");
    const fs::path input = root_ / "case_input";
    environment.resetInputFolder(input.string(), false);

    EXPECT_EQ(fs::path(environment.InputFolder()), input);
    EXPECT_FALSE(fs::exists(working_directory / "input"));
    EXPECT_TRUE(fs::is_directory(input));
}

TEST_F(IOEnvironmentTest, ResetFolderMethodsCreateNewDirectories)
{
    SPH::IOEnvironment environment(root_);
    const fs::path restart = root_ / "new_restart";
    const fs::path reload = root_ / "new_reload";
    const fs::path input = root_ / "new_input";

    environment.resetRestartFolder(restart.string(), false);
    environment.resetReloadFolder(reload.string(), false);
    environment.resetInputFolder(input.string(), false);

    EXPECT_EQ(fs::path(environment.RestartFolder()), restart);
    EXPECT_EQ(fs::path(environment.ReloadFolder()), reload);
    EXPECT_EQ(fs::path(environment.InputFolder()), input);
    EXPECT_TRUE(fs::is_directory(restart));
    EXPECT_TRUE(fs::is_directory(reload));
    EXPECT_TRUE(fs::is_directory(input));
}

TEST_F(IOEnvironmentTest, InitEnvironmentReusesSingletonAndResetsOutputRoot)
{
    SPH::IOEnvironment &first = SPH::IO::initEnvironment(root_ / "first", true, true);
    writeFile(root_ / "first" / "output" / "frame.vtp");

    SPH::IOEnvironment &second = SPH::IO::initEnvironment(root_ / "second", false, true);

    EXPECT_EQ(&first, &second);
    EXPECT_EQ(fs::path(second.OutputFolder()), root_ / "second" / "output");
    EXPECT_FALSE(fs::exists(root_ / "second" / "output" / "frame.vtp"));
    EXPECT_TRUE(fs::is_directory(root_ / "second" / "restart"));
    EXPECT_TRUE(fs::is_directory(root_ / "second" / "reload"));
    EXPECT_EQ(&SPH::IO::getEnvironment(), &second);
}

TEST_F(IOEnvironmentTest, LoggerCanSwitchBetweenFileAndNullSinks)
{
    const fs::path log_file = root_ / "logs" / "sphinxsys.log";
    const auto file_logger = SPH::IO::resetLogger(log_file, true);

    ASSERT_TRUE(SPH::IO::hasLogger());
    EXPECT_EQ(SPH::IO::getLogger(), file_logger);
    file_logger->info("IOEnvironment test log");
    file_logger->flush();
    ASSERT_TRUE(fs::is_regular_file(log_file));
    std::ifstream input(log_file);
    const std::string contents(
        (std::istreambuf_iterator<char>(input)),
        std::istreambuf_iterator<char>());
    EXPECT_NE(contents.find("IOEnvironment test log"), std::string::npos);

    const auto null_logger = SPH::IO::resetLogger({}, false);
    EXPECT_EQ(null_logger, file_logger);
    EXPECT_EQ(SPH::IO::getLogger(), null_logger);
}
