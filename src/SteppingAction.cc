#include "SteppingAction.hh"

// SLIC
#include "UserTrackInformation.hh"
#include "TrackUtil.hh"

// LCDD
#include "lcdd/core/UserRegionInformation.hh"

// Geant4
#include "G4Event.hh"
#include "G4EventManager.hh"
#include "G4SteppingManager.hh"
#include "G4UserSteppingAction.hh"
#include "G4Track.hh"
#include "G4VPhysicalVolume.hh"

// STL
#include <cmath>

namespace slic {

SteppingAction::SteppingAction() :
        Module("SteppingAction", false, true), m_gyrationTrackID(-1), m_gyrationStep(-1), m_gyrationEnergy(0.) {
}

SteppingAction::~SteppingAction() {
}

void SteppingAction::UserSteppingAction(const G4Step* step) {

    /* Check for back scattering. */
    if (isBackScattering(step) && step->GetStepLength() != 0.) {

        // Get track information.
        UserTrackInformation* trackInfo = (UserTrackInformation*) fpSteppingManager->GetTrack()->GetUserInformation();

        // Need to start making track information if doesn't exist because these tracks or daughters could leave tracker hits.
        if (trackInfo == NULL)
            // Add new track information but don't save.  The tracker hit processor can turn saving on.
            trackInfo = TrackUtil::setupUserTrackInformation(fpSteppingManager->GetTrack(), false);

        TrackSummary* trackSummary = trackInfo->getTrackSummary();

        //G4cout << "setting backscattering flag" << G4endl;
        trackSummary->update(fpSteppingManager->GetTrack());
        trackSummary->setBackScattering();

        // Suspend backscattering tracks to postpone them to the end of shower development.
        fpSteppingManager->GetTrack()->SetTrackStatus(fSuspend);

        //G4cout << "suspended backscattering track " << fpSteppingManager->GetTrack()->GetTrackID() << G4endl;
    }

    /* Check if the track should be killed. */
    checkKillTrack(step);

    /* Check if the track is only gyrating in the magnetic field. */
    checkGyratingTrack(step);

    m_pluginManager->stepping(step);
}

void SteppingAction::checkKillTrack(const G4Step* aStep) {
    /* Check if the region of the pre-point has tracking killing enabled. */
    UserRegionInformation* regionInfo = UserRegionInformation::getRegionInformation(aStep->GetPreStepPoint());
    if (regionInfo->getKillTracks()) {
        /* Kill the track if region track kill flag is set to true. */
        log() << LOG::always << "Killing track: " << aStep->GetTrack()->GetTrackID() << LOG::done;
        aStep->GetTrack()->SetTrackStatus(fStopAndKill);
    }
}

void SteppingAction::checkGyratingTrack(const G4Step* aStep) {

    G4Track* track = aStep->GetTrack();
    const G4int stepNumber = track->GetCurrentStepNumber();

    // This is called for every step, so get out quickly for nearly all of them.
    if (stepNumber % GYRATION_STEP_WINDOW != 0)
        return;

    // Only tracks that Geant4 will continue to step, and that are bent by the field.
    const G4TrackStatus status = track->GetTrackStatus();
    if ((status != fAlive && status != fSuspend) || track->GetDynamicParticle()->GetCharge() == 0.)
        return;

    const G4double energy = track->GetKineticEnergy();

    /*
     * Only compare with the check of this same track one window ago. Track IDs are reused in
     * every event, but a track must itself have made the previous check to get here.
     */
    const bool hasPrevious = (m_gyrationTrackID == track->GetTrackID()) && (m_gyrationStep == stepNumber - GYRATION_STEP_WINDOW);
    const G4double previousEnergy = m_gyrationEnergy;

    m_gyrationTrackID = track->GetTrackID();
    m_gyrationStep = stepNumber;
    m_gyrationEnergy = energy;

    if (!hasPrevious || energy >= GYRATION_MAX_ENERGY || std::abs(previousEnergy - energy) >= GYRATION_MIN_ENERGY_LOSS * previousEnergy)
        return;

    const G4Event* event = G4EventManager::GetEventManager()->GetConstCurrentEvent();
    const G4VPhysicalVolume* volume = track->GetVolume();
    log() << LOG::warning << "Killing gyrating track: event " << (event ? event->GetEventID() : -1)
          << ", track " << track->GetTrackID() << " (" << track->GetDefinition()->GetParticleName() << "), kinetic energy "
          << energy / CLHEP::keV << " keV, step " << stepNumber << ", position " << track->GetPosition() / CLHEP::mm
          << " mm in " << (volume ? volume->GetName() : G4String("none")) << LOG::done;
    track->SetTrackStatus(fStopAndKill);
}

bool SteppingAction::isBackScattering(const G4Step* step) {

    /* Get pre-point info. */
    const G4StepPoint* prePoint = step->GetPreStepPoint();
    const G4StepPoint* postPoint = step->GetPostStepPoint();
    const UserRegionInformation* prePointRegionInfo = (UserRegionInformation*) prePoint->GetTouchableHandle()->GetVolume()->GetLogicalVolume()->GetRegion()->GetUserInformation();
    G4bool prePointInsideTrackerRegion = prePointRegionInfo->getStoreSecondaries();

    /* Get post-point info. */
    G4bool postPointInsideTrackerRegion = false;
    if (postPoint->GetTouchableHandle()->GetVolume() != NULL) {
        const UserRegionInformation* postPointRegionInfo = (UserRegionInformation*) postPoint->GetTouchableHandle()->GetVolume()->GetLogicalVolume()->GetRegion()->GetUserInformation();
        postPointInsideTrackerRegion = postPointRegionInfo->getStoreSecondaries();
    }

    /* Track is backscattering if it steps from a non-tracking region back into a tracking region. */
    return ((!prePointInsideTrackerRegion) && postPointInsideTrackerRegion);
}

} // namespace slic
