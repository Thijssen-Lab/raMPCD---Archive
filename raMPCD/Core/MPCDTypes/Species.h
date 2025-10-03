#ifndef SPECIES_H
#define SPECIES_H

#include "Utils/types.h"

struct Species {
    int pop;  ///< Population size of the species
    scal mass;  ///< Mass of each particle in this species
    scal dens;  ///< Number density of the species (particles per cell)
    scal3 grav;  ///< Gravitational acceleration vector for the species
};

#endif //SPECIES_H
