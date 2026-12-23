#ifndef IMPLICITCOLLISIONS_H
#define IMPLICITCOLLISIONS_H

void collisionSources();   // temperatures, then the sources dnr, dEr from collisions()
void collisionJacobian();  // d(source)/d(density, energy) at every mesh point
void implicitCollisions(); // correct the rates of change for the change of the sources during the step

#endif
