#include "PhMattActionInitialization.hh"


PhMattActionInitialization::PhMattActionInitialization(SimFlags* flags) : fFlags(flags) 
{

}
PhMattActionInitialization::~PhMattActionInitialization()
{

}
// Histogram will be created in the master thread. runAction needs ot be initialized also in the master thread
void PhMattActionInitialization::BuildForMaster() const
{
    PhMattRunAction *runAction = new PhMattRunAction(fFlags);
    SetUserAction(runAction);
}

void PhMattActionInitialization::Build() const
{
    PhMattEventAction *eventAction = new PhMattEventAction(fFlags);
    SetUserAction(eventAction);
    PhMattRunAction *runAction = new PhMattRunAction(fFlags);
    SetUserAction(runAction);
    SetUserAction(new PhMattPrimaryGenerator(fFlags, eventAction));

    PhMattSteppingAction *stepAction = new PhMattSteppingAction(fFlags);
    SetUserAction(stepAction);

    PhMattTrackingAction *trackingAction = new PhMattTrackingAction(fFlags);
    //Tracking Initialization for customized tracking
    SetUserAction(trackingAction);

}
