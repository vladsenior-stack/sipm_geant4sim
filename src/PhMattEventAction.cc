#include "PhMattEventAction.hh"

// Thread safe event progress 
namespace
{
    G4int g4EventCounter = 0;
    G4Mutex g4CounterMutex = G4MUTEX_INITIALIZER;
    std::chrono::time_point<std::chrono::steady_clock> g4StartTime;
    bool gStartTimeInitialized = false;
}


PhMattEventAction::PhMattEventAction(SimFlags* flags):fFlags(flags)
{
    
}

PhMattEventAction::~PhMattEventAction()
{
   
}

void PhMattEventAction::BeginOfEventAction(const G4Event* event)
{
    auto analysisManager = G4AnalysisManager::Instance();
    for (G4int index = 0; index < event->GetNumberOfPrimaryVertex(); ++index)
    {
        const G4ThreeVector position = event->GetPrimaryVertex(index)->GetPosition();
        analysisManager->FillH3(0, position.x() / mm, position.y() / mm, position.z() / mm);
    }
    // Current time for progress bar
    //g4StartTime = std::chrono::steady_clock::now();
}

void PhMattEventAction::EndOfEventAction(const G4Event* event) 
{   
    
    if (fFlags->isBatch)
    {
        // Implementation of a rudimentary progress bar. Added thread safety
        G4AutoLock lock(&g4CounterMutex);
        ++g4EventCounter;
        // Initialize the timing only once in working thread space
        if (!gStartTimeInitialized) {
            g4StartTime = std::chrono::steady_clock::now();
            gStartTimeInitialized = true;
        }

        // Current event
        G4int eventID = g4EventCounter;
        // Total # of events
        const G4Run *currentRun = G4RunManager::GetRunManager()->GetCurrentRun();
        // Skip progress bar logic in visual/manual mode or if run is not valid
        if (!currentRun) return;
        G4int totalEvents = currentRun->GetNumberOfEventToBeProcessed();
        if(totalEvents <= 0) return;

        int barWidth = 50;
        int step = (totalEvents >= 100) ? (totalEvents / 100) : 1;

        if (eventID % step == 0 || eventID == totalEvents) 
        {
            // Timing info
            auto now = std::chrono::steady_clock::now();
            auto elapsed = std::chrono::duration_cast<std::chrono::seconds>(now - g4StartTime).count();
            // Run percentage info
            G4double percent = 100.0 * eventID / totalEvents;
            int eta = (percent > 0.0) ? static_cast<int>((elapsed * (100 / percent))) :0;

            // Timing format
            auto formatTime = [](int seconds) {
                int h = seconds / 3600;
                int m = (seconds % 3600) / 60;
                int s = seconds % 60;
                std::ostringstream oss;
                if (h > 0) oss << h << "h ";
                if (m > 0 || h > 0) oss << m << "m ";
                oss << s << "s";
                return oss.str();
            };
            
            std::cout << "\rProgress: " << std::setw(6) << std::fixed << std::setprecision(1)
                    << percent << "% completed" << ". Current event: " << eventID << ". Out of total events: " << totalEvents << ". Elapsed: " << formatTime(elapsed) << " | "
                    << "ETA: " << formatTime(eta) << std::flush;
            
            if (eventID == totalEvents)
            {
                std::cout << std::endl;
                g4EventCounter = 0;
                gStartTimeInitialized = false;
            }
            
        }
    }

    



}
