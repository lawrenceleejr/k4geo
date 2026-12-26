# MAIA detector models - Overview

The following MAIA detector models are available in k4geo ( current production models **MAIA_v0** )

| Model         |  Description               | Hcal   |  Ecal   | Muon     | Status            |
| ------------- | ---------------------------|--------|---------|----------|-------------------|
| MAIA_v0	    | Initial MAIA design        | sci    | Si      | RPC      |  validated        |
| ------------- | ---------------------------|--------|---------|----------|-------------------|

## Details

### MAIA_v0
- Initial detector model
- Used for ESPPU 2026 update and 2502.00181
- Compact file: [./MAIA_v0/MAIA_v0.xml](./MAIA_v0/MAIA_v0.xml)

By default `ddsim` also writes the truth particles of showers inside the nozzles, which can be most of the output file.
To leave them out, which does not change the simulation or the hits, use

    ddsim --part.userParticleHandler Geant4TVUserParticleHandler ...

or `SIM.part.userParticleHandler = "Geant4TVUserParticleHandler"` in the steering file. Hits from a particle that
is left out are linked to its closest ancestor that is kept.
