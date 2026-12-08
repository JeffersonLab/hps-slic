#ifndef SLIC_STEPPINGACTION_HH_
#define SLIC_STEPPINGACTION_HH_ 1

// SLIC
#include "Module.hh"
#include "PluginManagerAccessor.hh"

// Geant4
#include "G4UserSteppingAction.hh"
#include "G4Track.hh"
#include "G4Step.hh"
#include "G4StepPoint.hh"
#include "CLHEP/Units/SystemOfUnits.h"

class UserRegionInformation;

namespace slic {

/**
 * @class SteppingAction
 * @brief Implementation of G4UserSteppingAction.
 */
class SteppingAction: public G4UserSteppingAction, public Module, public PluginManagerAccessor {

    public:

        /**
         * Class constructor.
         */
        SteppingAction();

        /**
         * Class destructor.
         */
        virtual ~SteppingAction();

        /**
         * Implementation of user stepping action.
         * @param[in] step The G4Step.
         */
        void UserSteppingAction(const G4Step* step);

        /**
         * Return true if this track appears to be backscattering from a non-tracking region
         * into the tracking region.
         * @return True if track is backscattering; false if not.
         */
        bool isBackScattering(const G4Step* step);

    private:

        /**
         * Kill a G4Track if it is inside a track-killing region.
         * @param[in] step The G4Step.
         */
        void checkKillTrack(const G4Step* step);

        /**
         * Kill a charged, low energy track that is only gyrating in the magnetic field.
         *
         * A soft electron that curls up in vacuum can graze a volume boundary on every turn,
         * e.g. the face of a vacuum volume inside another vacuum volume. It then takes
         * millions of steps while losing practically no energy, which hangs the event and,
         * because every step can add a trajectory point, also uses up the memory. Geant4 does
         * not catch this, since the track does advance on every other step.
         *
         * The kinetic energy is compared every GYRATION_STEP_WINDOW steps. The track is killed
         * if it is below GYRATION_MAX_ENERGY and lost less than a fraction
         * GYRATION_MIN_ENERGY_LOSS of its energy in the last window. The first comparison is
         * made at two windows, so no track with fewer steps is ever affected.
         * @param[in] step The G4Step.
         */
        void checkGyratingTrack(const G4Step* step);

    private:

        /* Number of steps between two checks of the kinetic energy. */
        static constexpr G4int GYRATION_STEP_WINDOW = 10000;

        /* Only tracks with a kinetic energy below this can be killed as gyrating. */
        static constexpr G4double GYRATION_MAX_ENERGY = 1.0 * CLHEP::MeV;

        /* Tracks which lost at least this fraction of their energy in a window are kept. */
        static constexpr G4double GYRATION_MIN_ENERGY_LOSS = 0.01;

        /* Track ID, step number and kinetic energy at the last check. */
        G4int m_gyrationTrackID;
        G4int m_gyrationStep;
        G4double m_gyrationEnergy;
};
}

#endif
