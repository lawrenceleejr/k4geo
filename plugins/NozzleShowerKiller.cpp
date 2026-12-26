#include "DDG4/Factories.h"
#include "DDG4/Geant4EventAction.h"
#include "DDG4/Geant4SteppingAction.h"

#include <G4Electron.hh>
#include <G4EmCalculator.hh>
#include <G4Event.hh>
#include <G4Gamma.hh>
#include <G4LogicalVolume.hh>
#include <G4Material.hh>
#include <G4Polycone.hh>
#include <G4Positron.hh>
#include <G4Region.hh>
#include <G4RegionStore.hh>
#include <G4Step.hh>
#include <G4SystemOfUnits.hh>
#include <G4Track.hh>
#include <G4VPhysicalVolume.hh>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>

namespace dd4hep {
namespace sim {

  /**
   *  Stepping action that stops tracks buried so deep in the shielding nozzles of a muon collider
   *  detector that neither they nor their descendants are expected to come out again.
   *
   *  "Depth" is the shortest distance to the outer surface of the nozzle volume the track is in,
   *  or BoreWeight times the distance to its inner surface if that is less. The bore matters because
   *  soft electrons that reach it follow the magnetic field back to the interaction point.
   *  Shielding from the other nozzle layers is ignored.
   *  A track is stopped only if ALL of the following hold:
   *   - its energy is below MuonStoppingPower * depth, i.e. even a muon carrying away all of
   *     it would range out. Energetic particles are hence followed until they have showered;
   *   - e-, e+, gamma below PhotoNuclearThreshold: depth > EMDepth gamma attenuation lengths, using the
   *     longest attenuation length of any photon up to the energy of the track;
   *   - hadrons, and e-, e+, gamma above PhotoNuclearThreshold (which can make neutrons):
   *     depth > HadronDepth.
   *  Muons, neutrinos and anything exotic are never stopped.
   *
   *  With DryRun nothing is stopped. Instead the tracks that would have been are flagged together
   *  with all their descendants, and the energy these deposit in sensitive volumes, which is what
   *  would have been lost, is reported. Use it to validate settings.
   *
   *  \ingroup DD4HEP_SIMULATION
   */
  class NozzleShowerKiller : public Geant4SteppingAction {
    /// Outline of a volume in the (z, r) half-plane, and its gamma attenuation lengths
    struct Shield {
      const G4LogicalVolume* volume{nullptr};
      std::vector<std::array<double, 2>> outer{};
      std::vector<std::array<double, 2>> inner{};
      std::vector<double> attenuation{};
    };

    static constexpr int s_nBins = 120;
    static constexpr double s_eMin = 10 * CLHEP::keV;

    std::string m_regionName{};
    double m_emDepth{0};
    double m_hadronDepth{0};
    double m_boreWeight{0};
    double m_photoNuclearThreshold{0};
    double m_muonStoppingPower{0};
    bool m_dryRun{false};

    const G4Region* m_region{nullptr};
    std::map<const G4LogicalVolume*, Shield> m_shields{};
    const Shield* m_lastShield{nullptr};
    std::unordered_set<int> m_flagged{};
    /// Secondaries made before their parent was flagged: these would still have been simulated
    std::unordered_set<const G4Track*> m_spared{};

    std::size_t m_steps{0}, m_nozzleSteps{0}, m_flaggedSteps{0}, m_stopped{0};
    std::size_t m_sensitiveSteps{0}, m_lostSteps{0};
    double m_stoppedEnergy{0}, m_sensitiveEnergy{0}, m_lostEnergy{0};

  public:
    NozzleShowerKiller(Geant4Context* ctxt, const std::string& nam) : Geant4SteppingAction(ctxt, nam) {
      declareProperty("Region", m_regionName = "NozzleRegion");
      declareProperty("EMDepth", m_emDepth = 10.);
      declareProperty("HadronDepth", m_hadronDepth = 30. * CLHEP::cm);
      declareProperty("BoreWeight", m_boreWeight = 1.);
      declareProperty("PhotoNuclearThreshold", m_photoNuclearThreshold = 6. * CLHEP::MeV);
      declareProperty("MuonStoppingPower", m_muonStoppingPower = 20. * CLHEP::MeV / CLHEP::cm);
      declareProperty("DryRun", m_dryRun = false);
      eventAction().callAtBegin(this, &NozzleShowerKiller::beginEvent);
    }

    virtual ~NozzleShowerKiller() {
      always("%s %zu tracks (%.4g GeV) in %s; %zu steps in total, %zu in the nozzles",
             m_dryRun ? "DryRun: would have stopped" : "Stopped", m_stopped, m_stoppedEnergy / CLHEP::GeV,
             m_regionName.c_str(), m_steps, m_nozzleSteps);
      if (m_dryRun)
        always("DryRun: would have saved %zu steps and lost %.6g of %.6g MeV (%zu of %zu steps) deposited in "
               "sensitive volumes",
               m_flaggedSteps, m_lostEnergy / CLHEP::MeV, m_sensitiveEnergy / CLHEP::MeV, m_lostSteps,
               m_sensitiveSteps);
    }

    void beginEvent(const G4Event*) {
      m_flagged.clear();
      m_spared.clear();
      if (!m_region) {
        m_region = G4RegionStore::GetInstance()->GetRegion(m_regionName, false);
        if (!m_region)
          throw std::runtime_error("NozzleShowerKiller: the geometry has no region " + m_regionName);
      }
    }

    void operator()(const G4Step* step, G4SteppingManager*) override {
      G4Track* track = step->GetTrack();
      const G4LogicalVolume* volume = step->GetPreStepPoint()->GetPhysicalVolume()->GetLogicalVolume();
      const bool inNozzle = volume->GetRegion() == m_region;
      ++m_steps;
      m_nozzleSteps += inNozzle;

      if (m_dryRun && audit(step, volume))
        return;
      // On a boundary the depth is zero, or the track is about to enter another volume
      if (!inNozzle || step->GetPostStepPoint()->GetStepStatus() == fGeomBoundary)
        return;
      if (track->GetTrackStatus() != fAlive && track->GetTrackStatus() != fStopButAlive)
        return;
      if (!isContained(step, volume))
        return;

      ++m_stopped;
      m_stoppedEnergy += track->GetKineticEnergy();
      if (m_dryRun) {
        m_flagged.insert(track->GetTrackID());
        m_spared.insert(step->GetSecondary()->begin(), step->GetSecondary()->end());
      } else
        track->SetTrackStatus(fStopAndKill);
    }

  private:
    /// Bookkeeping for DryRun, returns true if the track or one of its ancestors is flagged
    bool audit(const G4Step* step, const G4LogicalVolume* volume) {
      const G4Track* track = step->GetTrack();
      // Geant4 tracks parents before their secondaries, so looking one generation up is enough
      if (track->GetCurrentStepNumber() == 1 && !m_spared.erase(track) && m_flagged.count(track->GetParentID()))
        m_flagged.insert(track->GetTrackID());
      const bool flagged = m_flagged.count(track->GetTrackID());
      m_flaggedSteps += flagged;
      const double edep = step->GetTotalEnergyDeposit();
      if (edep > 0 && volume->GetSensitiveDetector()) {
        ++m_sensitiveSteps;
        m_sensitiveEnergy += edep;
        if (flagged) {
          ++m_lostSteps;
          m_lostEnergy += edep;
        }
      }
      return flagged;
    }

    bool isContained(const G4Step* step, const G4LogicalVolume* volume) {
      const G4Track* track = step->GetTrack();
      const G4ParticleDefinition* particle = track->GetDefinition();
      const bool isEM =
          particle == G4Gamma::Definition() || particle == G4Electron::Definition() || particle == G4Positron::Definition();
      const std::string& type = particle->GetParticleType();
      if (!isEM && type != "baryon" && type != "meson" && type != "nucleus")
        return false;

      // Energy that can end up in secondaries, including decay or annihilation of the particle
      double energy = track->GetKineticEnergy();
      if (particle == G4Positron::Definition())
        energy += 2 * CLHEP::electron_mass_c2;
      else if (!isEM) {
        const int baryons = particle->GetBaryonNumber();
        energy += std::max(0., particle->GetPDGMass() - baryons * CLHEP::proton_mass_c2);
      }

      const Shield& shield = getShield(volume);
      if (shield.outer.empty())
        return false;
      const G4ThreeVector pos =
          step->GetPreStepPoint()->GetTouchable()->GetHistory()->GetTopTransform().TransformPoint(track->GetPosition());
      const double depth = std::min(distance(shield.outer, pos.z(), pos.perp()),
                                    m_boreWeight * distance(shield.inner, pos.z(), pos.perp()));

      if (energy > m_muonStoppingPower * depth)
        return false;
      if (isEM && energy < m_photoNuclearThreshold)
        return depth > m_emDepth * attenuationLength(shield, energy);
      return depth > m_hadronDepth;
    }

    static double distance(const std::vector<std::array<double, 2>>& outline, double z, double r) {
      double best = std::numeric_limits<double>::max();
      for (std::size_t i = 1; i < outline.size(); ++i) {
        const auto& [z0, r0] = outline[i - 1];
        const auto& [z1, r1] = outline[i];
        const double dz = z1 - z0, dr = r1 - r0, len2 = dz * dz + dr * dr;
        const double t = len2 > 0 ? std::clamp(((z - z0) * dz + (r - r0) * dr) / len2, 0., 1.) : 0.;
        best = std::min(best, std::hypot(z - z0 - t * dz, r - r0 - t * dr));
      }
      return best;
    }

    double binEnergy(int i) const { return s_eMin * std::pow(m_photoNuclearThreshold / s_eMin, double(i) / s_nBins); }

    double attenuationLength(const Shield& shield, double energy) const {
      const double x = s_nBins * std::log(energy / s_eMin) / std::log(m_photoNuclearThreshold / s_eMin);
      return shield.attenuation[std::clamp(int(std::ceil(x)), 0, s_nBins)];
    }

    const Shield& getShield(const G4LogicalVolume* volume) {
      if (m_lastShield && m_lastShield->volume == volume)
        return *m_lastShield;
      auto [it, isNew] = m_shields.try_emplace(volume);
      m_lastShield = &it->second;
      if (isNew)
        build(it->second, volume);
      return it->second;
    }

    void build(Shield& shield, const G4LogicalVolume* volume) {
      shield.volume = volume;
      const auto* cone = dynamic_cast<const G4Polycone*>(volume->GetSolid());
      const auto* par = cone ? cone->GetOriginalParameters() : nullptr;
      if (!par || par->Num_z_planes < 2 || par->Opening_angle < CLHEP::twopi - 1e-6) {
        warning("%s is not a full polycone, no tracks will be stopped in it", volume->GetName().c_str());
        return;
      }
      const int last = par->Num_z_planes - 1;
      shield.outer.push_back({par->Z_values[0], par->Rmin[0]});
      for (int i = 0; i <= last; ++i) {
        shield.outer.push_back({par->Z_values[i], par->Rmax[i]});
        shield.inner.push_back({par->Z_values[i], par->Rmin[i]});
      }
      shield.outer.push_back({par->Z_values[last], par->Rmin[last]});

      G4EmCalculator calculator;
      double longest = 0;
      for (int i = 0; i <= s_nBins; ++i) {
        longest = std::max(longest, calculator.ComputeGammaAttenuationLength(binEnergy(i), volume->GetMaterial()));
        shield.attenuation.push_back(longest);
      }
      info("%s: longest gamma attenuation length below %.3g MeV is %.3g cm", volume->GetName().c_str(),
           m_photoNuclearThreshold / CLHEP::MeV, longest / CLHEP::cm);
    }
  };

} // namespace sim
} // namespace dd4hep

DECLARE_GEANT4ACTION_NS(dd4hep::sim, NozzleShowerKiller)
