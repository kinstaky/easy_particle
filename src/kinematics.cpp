#include "include/kinematics.h"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace easyparticle {
namespace {

double PolarAngle(const Eigen::Vector3d &v) {
	return std::atan2(std::hypot(v.x(), v.y()), v.z());
}

double AzimuthalAngle(const Eigen::Vector3d &v) {
	return std::atan2(v.y(), v.x());
}

Eigen::Quaterniond LocalToLab(const Eigen::Vector3d &axis) {
	const Eigen::AngleAxisd tilt(PolarAngle(axis), Eigen::Vector3d::UnitY());
	const Eigen::AngleAxisd azimuth(AzimuthalAngle(axis), Eigen::Vector3d::UnitZ());
	return azimuth * tilt;
}

Eigen::Vector3d BoostFragment(
	Eigen::Vector3d momentum, double mass, double cm_momentum,
	double gamma, double gamma_beta
) {
	const double boost = gamma_beta * std::hypot(mass, cm_momentum);
	momentum.z() = gamma * momentum.z() + boost;
	return momentum;
}

void TwoBody(
	double invariant_mass, double lab_energy, double lab_momentum,
	const Eigen::Vector3d &axis, const Eigen::Vector3d &direction,
	Particle &fragment0, Particle &fragment1
) {
	const double mass0 = fragment0.Mass();
	const double mass1 = fragment1.Mass();
	const double threshold = mass0 + mass1;
	const double excess = invariant_mass - threshold;
	const double tolerance = 8 * std::numeric_limits<double>::epsilon() * threshold;
	if (excess < -tolerance) {
		throw std::domain_error("Two-body event is below threshold");
	}

	double cm_momentum = 0.0;
	if (excess > tolerance) {
		cm_momentum = std::sqrt(excess * (invariant_mass + threshold)
			* (invariant_mass - mass0 + mass1) * (invariant_mass + mass0 - mass1))
			/ (2 * invariant_mass);
	}

	const Eigen::Vector3d local = cm_momentum
		* DirectionVector(PolarAngle(direction), AzimuthalAngle(direction));
	const double gamma = lab_energy / invariant_mass;
	const double gamma_beta = lab_momentum / invariant_mass;
	const Eigen::Quaterniond rotation = LocalToLab(axis);
	const auto set_fragment = [&](Particle &fragment, Eigen::Vector3d momentum) {
		// Collinear boosts can cancel to within roundoff.
		const double zero_tolerance = 8 * std::numeric_limits<double>::epsilon()
			* (gamma * cm_momentum + gamma_beta * std::hypot(fragment.Mass(), cm_momentum));
		if (momentum.norm() <= zero_tolerance) {
			fragment.SetDirection(axis).SetMomentum(0.0);
		} else {
			fragment.SetMomentum(rotation * momentum);
		}
	};
	set_fragment(fragment0, BoostFragment(local, mass0, cm_momentum, gamma, gamma_beta));
	set_fragment(fragment1, BoostFragment(-local, mass1, cm_momentum, gamma, gamma_beta));
}

} // namespace

void Scatter(
	const Particle &beam, const Particle &target,
	const Eigen::Vector3d &scatter_direction, Particle &fragment0, Particle &fragment1
) {
	const double lab_energy = beam.Energy() + target.Mass();
	const double threshold_mass = beam.Mass() + target.Mass();
	const double invariant_mass = std::sqrt(threshold_mass * threshold_mass
		+ 2 * target.Mass() * beam.KineticEnergy());
	TwoBody(invariant_mass, lab_energy, beam.Momentum(), beam.Direction(),
		scatter_direction, fragment0, fragment1);
}

void Breakup(
	const Particle &parent, const Eigen::Vector3d &breakup_direction,
	Particle &fragment0, Particle &fragment1
) {
	TwoBody(parent.Mass(), parent.Energy(), parent.Momentum(), parent.Direction(),
		breakup_direction, fragment0, fragment1);
}

Eigen::Vector3d Rotate(
	const Eigen::Vector3d &parent,
	const Eigen::Vector3d &child
) {
	return LocalToLab(parent) * DirectionVector(PolarAngle(child), AzimuthalAngle(child));
}


Eigen::Vector3d DirectionVector(
	double theta,
	double phi
) {
	return Eigen::Vector3d(
		sin(theta)*cos(phi),
		sin(theta)*sin(phi),
		cos(theta)
	);
}

} // namespace easyparticle
