#include "include/particle.h"
#include "include/nuclear_data.h"
#include "include/constants.h"

#include <cmath>
#include <limits>

namespace easyparticle {
namespace {

double PolarAngle(const Eigen::Vector3d &v) {
	return std::atan2(std::hypot(v.x(), v.y()), v.z());
}

double AzimuthalAngle(const Eigen::Vector3d &v) {
	return std::atan2(v.y(), v.x());
}

} // namespace

double Particle::Polar() const {
	return PolarAngle(direction_);
}

double Particle::Azimuthal() const {
	return AzimuthalAngle(direction_);
}


Particle::Particle(
	int z,
	int a,
	double kinetic,
	const Eigen::Vector3d &direction,
	int q,
	double excitation
) :
	z_(z),
	a_(a),
	q_(q),
	excitation_(excitation),
	kinetic_(kinetic),
	direction_(direction.normalized())
{
	// get mass
	mass_ = GetMass(z_, a_);
	// calculate energy
	energy_ = mass_ + excitation_ + kinetic_;
	// calculate momentum
	momentum_ = MomentumFromKinetic(mass_ + excitation_, kinetic_);
}


Particle& Particle::SetMass0(double mass) {
	mass_ = mass;
	// update energy
	energy_ = mass_ + excitation_ + kinetic_;
	// update momentum
	momentum_ = MomentumFromKinetic(mass_ + excitation_, kinetic_);
	return *this;
}


Particle& Particle::LostKineticEnergy(catima::Material material) {
	// Effective path length is corrected by incidence angle.
	material.thickness(material.thickness() / cos(Polar()));
	double mass_in_u = (mass_ + excitation_) / atomic_mass_unit;
	catima::Projectile projectile(mass_in_u, z_, 0, kinetic_ / mass_in_u);
	// calculate kinetic energy lost in the material
	kinetic_ = catima::energy_out(projectile, material) * mass_in_u;
	// update energy
	energy_ = mass_ + excitation_ + kinetic_;
	// update momentum
	momentum_ = MomentumFromKinetic(mass_ + excitation_, kinetic_);
	return *this;
}

double Particle::ResidualEnergy(catima::Material material) const {
	if (material.thickness() == 0.0 || kinetic_ == 0.0) return kinetic_;

	const double mass_in_u = Mass() / atomic_mass_unit;
	const double entrance = kinetic_ / mass_in_u;
	if (entrance <= catima::Ezero) return 0.0;

	catima::Projectile projectile(mass_in_u, z_, 0, entrance);
	const double remaining = catima::range(projectile, material) - material.thickness();
	if (remaining <= 0.0) return 0.0;

	const double direct = catima::energy_out(projectile, material);
	if (direct >= catima::Ezero && direct <= entrance) return direct * mass_in_u;

	// CATIMA's solver can step below its energy cutoff before the range
	// is exhausted. Invert the same range table within its valid interval.
	double low = catima::Ezero;
	double high = entrance;
	for (int i = 0; i < 52; ++i) {
		const double mid = (low + high) / 2.0;
		if (catima::range(projectile(mid), material) < remaining) {
			low = mid;
		} else {
			high = mid;
		}
	}
	return (low + high) / 2.0 * mass_in_u;
}

double Particle::Range(catima::Material material) const {
	const double mass_in_u = Mass() / atomic_mass_unit;
	const double entrance = kinetic_ / mass_in_u;
	if (entrance <= catima::Ezero) return 0.0;
	if (material.density() == 0.0) return std::numeric_limits<double>::infinity();
	const catima::Projectile projectile(mass_in_u, z_, 0, entrance);
	return catima::range(projectile, material) / (100.0 * material.density());
}

Particle& Particle::AddKineticEnergy(double energy) {
	kinetic_ += energy;
	// update energy
	energy_ = mass_ + excitation_ + kinetic_;
	// update momentum
	momentum_ = MomentumFromKinetic(mass_ + excitation_, kinetic_);
	return *this;
}


Particle& Particle::SetKineticEnergy(double energy) {
	kinetic_ = energy;
	// update energy
	energy_ = mass_ + excitation_ + kinetic_;
	// update momentum
	momentum_ = MomentumFromKinetic(mass_ + excitation_, kinetic_);
	return *this;
}


Particle& Particle::SetExcitationEnergy(double excitation) {
	excitation_ = excitation;
	// update energy
	energy_ = mass_ + excitation_ + kinetic_;
	// update momentum
	momentum_ = MomentumFromKinetic(mass_ + excitation_, kinetic_);
	return *this;
}


Particle& Particle::SetDirection(const Eigen::Vector3d &direction) {
	direction_ = direction.normalized();
	return *this;
}


Particle& Particle::SetMomentum(const Eigen::Vector3d &momentum) {
	direction_ = momentum.normalized();
	momentum_ = momentum.norm();
	// update kinetic energy
	kinetic_ = KineticFromMomentum(mass_ + excitation_, momentum_);
	// update energy
	energy_ = mass_ + excitation_ + kinetic_;
	return *this;
}


Particle& Particle::SetMomentum(double momentum) {
	momentum_ = momentum;
	// update kinetic energy
	kinetic_ = KineticFromMomentum(mass_ + excitation_, momentum_);
	// update energy
	energy_ = mass_ + excitation_ + kinetic_;
	return *this;
}


Particle Particle::operator+(const Particle &other) const {
	Particle result(
		z_ + other.z_,
		a_ + other.a_
	);
	Eigen::Vector3d momentum_vector =
		MomentumVector() + other.MomentumVector();
	result.direction_ = momentum_vector.normalized();
	result.momentum_ = momentum_vector.norm();
	result.energy_ = Energy() + other.Energy();
	double mass = sqrt(
		pow(result.energy_, 2.0) - pow(result.momentum_, 2.0)
	);
	result.excitation_ = mass - result.mass_;
	result.kinetic_ = result.energy_ - mass;
	return result;
}


Particle Particle::operator-(const Particle &other) const {
	Particle result(
		z_ - other.z_,
		a_ - other.a_
	);
	Eigen::Vector3d momentum_vector =
		MomentumVector() - other.MomentumVector();
	result.direction_ = momentum_vector.normalized();
	result.momentum_ = momentum_vector.norm();
	result.energy_ = Energy() - other.Energy();
	double mass = sqrt(
		pow(result.energy_, 2.0) - pow(result.momentum_, 2.0)
	);
	result.excitation_ = mass - result.mass_;
	result.kinetic_ = result.energy_ - mass;
	return result;
}



catima::Material SolidMaterial(
	std::initializer_list<std::array<double,3>> compound,
	double thickness
) {
	catima::Material material;
	for (auto &element : compound) {
		material.add_element(
			GetMassInUnit(element[1], element[0]),
			element[1],
			element[2]
		);
	}
	material.thickness(thickness * 1e-3);
	return material;
}


catima::Material GasMaterial(
	std::initializer_list<std::array<double,3>> compound,
	double pressure,
	double length,
	double temperature
) {
	catima::Material material;
	double molar_mass = 0.0; // g/mol
	for (auto &element : compound) {
		material.add_element(
			GetMassInUnit(element[1], element[0]),
			element[1],
			element[2]
		);
		molar_mass += GetAtomicMassInUnit(element[1], element[0]) * element[2];
	}
	// convert to Pa(kg*m^-1*s^-2), 0.0075006 = 760 / 1.01325e5
	pressure /= 0.0075006;
	// rho = g/mol * Pa / (J*K-1*mol-1*K) * (cm^3/m^3)
	//     = g/mol * kg*m^-1*s^-2 / (kg*m^2*s^-2*mol^-1*K^-1 * K) * (cm^3/m^3)
	material.density(molar_mass * pressure / (gas_constant * temperature) * 1e-6);
	material.thickness_cm(length * 100.0);
	return material;
}

} // namespace easyparticle
