#pragma once

#include "particle.h"

namespace easyparticle {

/// Scatter a beam on a stationary target. The beam-local CM direction belongs
/// to fragment0 and is rotated into the lab internally.
/// Throws std::domain_error below threshold without changing either fragment.
/// @param[in] beam beam particle
/// @param[in] target target particle
/// @param[in] scatter_direction direction of scattered particle in center of mass coordinate
/// @param[inout] fragment0 scattered particle 0: input Ex; output momentum and energy
/// @param[inout] fragment1 scattered particle 1: input Ex; output momentum and energy
void Scatter(
	const Particle &beam,
	const Particle &target,
	const Eigen::Vector3d &scatter_direction,
	Particle &fragment0,
	Particle &fragment1
);



/// Break up a parent into two fragments using a parent-local CM direction.
/// Throws std::domain_error below threshold without changing either fragment.
/// @param[in] parent parent particle
/// @param[in] breakup_direction direction of breakup in center of mass coordinate
/// @param[inout] fragment0 scattered particle 0: input mass, Ex; output momentum, energy
/// @param[inout] fragment1 scattered particle 1: input mass, Ex; output momentum, energy
void Breakup(
	const Particle &parent,
	const Eigen::Vector3d &breakup_direction,
	Particle &fragment0,
	Particle &fragment1
);



/// @brief Rotate child vector in local coordinate system to world coordinate system
///		Parent is local coordinate system's direction in world coordinate system.
///		Child is rotating vector's direction in local coordinate system.
///		Output the rotated vector's direction in world coordinate system.
/// @param[in] parent direction of local coordinate system in world coordinate system
/// @param[in] child direction of rotating vector in loal coordinate system
/// @returns direction of rotated vector in world coordinate system
Eigen::Vector3d Rotate(
	const Eigen::Vector3d &parent,
	const Eigen::Vector3d &child
);


/// @brief Generate direction (unit) vector from polar and azimuthal angle
/// @param[in] theta polar angle in radian
/// @param[in] phi azimuthal angle in radian
/// @returns direction vector in world coordinate system
Eigen::Vector3d DirectionVector(
	double theta,
	double phi
);

} // namespace easyparticle
