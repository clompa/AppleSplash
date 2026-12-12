#pragma once
#include "output.h"

/** Register/update each prepared object's physical mesh, inset and samples.
 * Polyscope supplies independent visibility toggles for the three structures.
 */
void display_mesh_objects(const apple::Simulation<3> &simulation, const apple::Frame<3> &frame);
