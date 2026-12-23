#ifndef SPECIES_H
#define SPECIES_H

#include "globalVariables.h"

// Everything the solver needs to know about one species. The table in species.cpp replaces
// separate code for every species: loop over species() instead.
struct Species {
    double z, m;         // charge, mass number
    const double *nwall; // H2 and He: density kept fixed at the walls (null for the others)
    double Tmin, Tmax;   // limits of the temperature [eV]
    Vec *T, *nu;         // temperature, collision frequency (null for carbon)

    Vec *n, *xn;   // density and its slope
    Vec *n1, *xn1; // the same at the previous step
    Vec *Sn, *dn;  // source, and rate of change over the step

    Vec *E, *xE, *E1, *xE1, *SE, *dE; // the same for the energy (null for carbon: fixed temperature)
};

// Electrons first, then the heavy species; carbon only if bimpur
const std::vector<Species> &species();

#endif // SPECIES_H
