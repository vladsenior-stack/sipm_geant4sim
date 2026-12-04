#include "G4RunManager.hh"
#include "G4MTRunManager.hh"
#include "G4UImanager.hh"
#include "G4VisExecutive.hh"
#include "G4UIExecutive.hh"
#include "Randomize.hh"
#include "PhMattConfig.hh"
#include "PhMattPhysicsList.hh"
#include "PhMattDetectorConstruction.hh"
#include "PhMattActionInitialization.hh"
#include "PhMattSubmissionTests.hh"

#include <cstdlib>
#include <ctime>
#include <filesystem>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>

namespace
{
std::string EnvironmentValue(const char* name)
{
    const char* value = std::getenv(name);
    return value ? value : "";
}
}

int main(int argc, char** argv)
{
    namespace fs = std::filesystem;
    try
    {
        CLHEP::HepRandom::setTheSeed(static_cast<G4long>(std::time(nullptr)));
        SimFlags flags;

        const auto localPath = EnvironmentValue("LOCAL_PATH");
        const fs::path project = localPath.empty() ? KRANOS_SOURCE_DIR : localPath;
        const fs::path build = KRANOS_BINARY_DIR;
        const auto config = EnvironmentValue("SIMU_CONFIG");
        flags.configFile = fs::absolute(config.empty() ? project / "configs/flags.cfg" : fs::path(config))
                               .lexically_normal().string();
        LoadSimFlagsFromFile(flags.configFile, flags);

        const auto mode = EnvironmentValue("KRANOS_RUN_MODE");
        if (!mode.empty()) flags.runMode = mode;
        if (flags.runMode.empty() || flags.runMode == "auto")
            flags.runMode = EnvironmentValue("HOME").find("desy.de") != std::string::npos ? "naf" : "local";
        if (flags.runMode != "local" && flags.runMode != "naf")
            throw std::runtime_error("runMode must be local, naf, or auto.");
        const bool local = flags.runMode == "local";

        const auto nafUser = EnvironmentValue("NAF_USER");
        const auto nafPath = EnvironmentValue("NAF_PATH");
        const fs::path nafProject = nafUser.empty() || nafPath.empty()
            ? project : fs::path("/afs/desy.de/user") / nafUser.substr(0, 1) / nafUser / nafPath;
        flags.outputPathLocal = (project / flags.outputPathLocal).string();
        flags.outputPathNAF = (nafProject / flags.outputPathNAF).string();
        flags.macroFileLocal = (build / flags.macroFileLocal).string();
        flags.macroFileNAF = (build / flags.macroFileNAF).string();

        bool test = false;
        for (int i = 1; i < argc; ++i)
            if (std::string(argv[i]) == "--test") test = true;

        const fs::path macro = test ? build / "run_test.mac" :
            fs::path(local ? flags.macroFileLocal : flags.macroFileNAF);
        if (!fs::is_regular_file(macro))
            throw std::runtime_error("Cannot read Geant4 macro: " + macro.string());
        const bool visual = !test && macro.filename().string().find("vis") != std::string::npos;
        flags.isBatch = !visual && !test;
        if (flags.isBatch && flags.numEvents <= 0)
            throw std::runtime_error("numEvents must be positive for a batch run.");
        submissionTest(flags, (build / "job.submit").string());

        MaterialConfig materialConfig;
#if defined(G4MULTITHREADED)
        auto runManager = std::make_unique<G4MTRunManager>();
        const int threads = local ? flags.numThreadsLocal : flags.numThreadsNAF;
        if (threads < 1) throw std::runtime_error("The thread count must be positive.");
        runManager->SetNumberOfThreads(threads);
#else
        auto runManager = std::make_unique<G4RunManager>();
#endif
        runManager->SetUserInitialization(new PhMattPhysicsList(&flags));
        runManager->SetUserInitialization(new PhMattDetectorConstruction(&flags, &materialConfig));
        runManager->SetUserInitialization(new PhMattActionInitialization(&flags));

        auto* uiManager = G4UImanager::GetUIpointer();
        std::unique_ptr<G4UIExecutive> ui;
        std::unique_ptr<G4VisExecutive> vis;
        if (visual)
        {
            ui = std::make_unique<G4UIExecutive>(argc, argv);
            vis = std::make_unique<G4VisExecutive>();
            vis->Initialize();
        }

        uiManager->ExecuteMacroFile(macro.string().c_str());
        if (uiManager->GetLastReturnCode() != 0)
            throw std::runtime_error("Geant4 could not execute " + macro.string());
        if (flags.isBatch && uiManager->ApplyCommand("/run/beamOn " + std::to_string(flags.numEvents)) != 0)
            throw std::runtime_error("Geant4 could not start the batch run.");
        if (ui) ui->SessionStart();

        std::cout << "\nSimulation completed. Good day!\n";
        return 0;
    }
    catch (const std::exception& error)
    {
        std::cerr << "KRANOS: " << error.what() << '\n';
        return 1;
    }
}
