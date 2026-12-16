#ifndef __PARTICLE_H__
#define __PARTICLE_H__

#include <string>
#include <catima/catima.h>
#include <Eigen/Dense>

namespace easyparticle {

class Particle {
public:
	Particle(
		int z,
		int a,
		double kinetic = 0.0,
		const Eigen::Vector3d &direction = Eigen::Vector3d(0, 0, 1),
		int q = 0,
		double excitation = 0.0
	);


	/// @brief default copy constructor
	/// @param other other particle
	Particle(const Particle &other) = default;


	/// @brief default destructor
	~Particle() = default;


	/// @brief set mass at ground state in MeV/c^2
	/// @param mass mass at ground state in MeV/c^2
	/// @returns reference to self
	Particle& SetMass0(double mass);


	/// @brief get mass at ground state in MeV/c^2
	/// @returns mass at ground state in MeV/c^2
	inline double Mass0() const { return mass_; }


	/// @brief get mass (including excitation energy) in MeV/c^2
	/// @returns mass (including excitation energy) in MeV/c^2
	inline double Mass() const { return mass_ + excitation_; }


	/// @brief calculate kinetic energy lost in a material
	/// @param material material in catima
	/// @returns reference to self
	Particle& LostKineticEnergy(catima::Material material);
	/// Mean residual kinetic energy in total MeV per ion. Material thickness
	/// represents the true distance travelled, independent of direction.
	double ResidualEnergy(catima::Material material) const;
	/// Mean stopping range in metres at the material density, independent of thickness.
	double Range(catima::Material material) const;


	/// @brief add kinetic energy in MeV
	/// @param[in] energy energy in MeV
	/// @returns reference to self
	Particle& AddKineticEnergy(double energy);


	/// @brief set kinetic energy in MeV
	/// @param[in] energy energy in MeV
	/// @returns reference to self
	Particle& SetKineticEnergy(double energy);


	/// @brief get kinetic energy in MeV
	/// @returns kinetic energy in MeV
	inline double KineticEnergy() const { return kinetic_; }


	/// @brief get kinetic energy in MeV
	/// @returns kinetic energy in MeV
	inline double Energy() const { return energy_; }


	/// @brief set excitation energy in MeV
	/// @param[in] energy excitation energy in MeV
	/// @returns reference to self
	Particle& SetExcitationEnergy(double energy);


	/// @brief get excitation energy in MeV
	/// @returns excitation energy in MeV
	inline double ExcitationEnergy() const { return excitation_; }


	/// @brief set direction
	/// @param[in] direction direction vector
	/// @returns reference to self
	Particle& SetDirection(const Eigen::Vector3d &direction);


	/// @brief get direction vector
	/// @returns direction vector
	inline Eigen::Vector3d Direction() const { return direction_; }

	/// @brief get direction angle in radian
	/// @returns direction angle in radian
	double Polar() const;


	/// @brief get direction angle in radian
	/// @returns direction angle in radian
	double Azimuthal() const;


	/// @brief set momentum in MeV/c
	/// @param[in] momentum momentum vector in MeV/c
	/// @returns reference to self
	Particle& SetMomentum(const Eigen::Vector3d &momentum);


	/// @brief set momentum in MeV/c
	/// @param[in] momentum momentum in MeV/c
	/// @returns reference to self
	Particle& SetMomentum(double momentum);


	/// @brief get momentum value in MeV/c
	/// @return momentum value in MeV/c
	inline double Momentum() const { return momentum_; }


	/// @brief get momentum in MeV/c
	/// @returns momentum in MeV/c
	inline Eigen::Vector3d MomentumVector() const { return momentum_ * direction_; }


	/// @brief plus operator, get a new particle with added momentum, energy, charge and mass
	/// @param other other particle
	/// @return new particle with added momentum, energy, charge and mass
	Particle operator+(const Particle &other) const;


	/// @brief minus operator, get a new particle with subtracted momentum, energy, charge and mass
	/// @param other other particle
	/// @return new particle with subtracted momentum, energy, charge and mass
	Particle operator-(const Particle &other) const;


private:
	// atomic number
	int z_;
	// atomic mass
	int a_;
	// charge, 0 for ion
	int q_;
	// mass in MeV/c^2
	double mass_;
	// excitation energy in MeV
	double excitation_;
	// energy in MeV
	double energy_;
	// kinetic energy in MeV
	double kinetic_;
	// momentum value in MeV/c
	double momentum_;
	// momentum in MeV/c
	Eigen::Vector3d direction_;
};


/// @brief get momentum from kinematic energy
/// @param[in] mass mass of particle
/// @param[in] kinetic kinetic energy of particle
/// @returns momentum of particle
inline double MomentumFromKinetic(double mass, double kinetic) {
	return sqrt((2.0 * mass + kinetic) * kinetic);
}


/// @brief get kinetic energy from momentum
/// @param[in] mass mass of particle
/// @param[in] momentum momentum of particle
/// @returns kinetic energy of particle
inline double KineticFromMomentum(double mass, double momentum) {
	return sqrt(pow(momentum, 2.0) + pow(mass, 2.0)) - mass;
}


/// @brief create gas material
/// @param compound compound in catima format, {a, z, stoichiometric}
/// @param pressure pressure in Torr
/// @param length length in metres
/// @param temperature absolute temperature in kelvin (default 293.15)
/// @returns gas material in catima format
/// @code{.cpp}
/// catima::Material h2 = GasMaterial({{1,1,2}}, 200.0, 1.0);
/// @endcode
catima::Material GasMaterial(
	std::initializer_list<std::array<double,3>> compound,
	double pressure,
	double length,
	double temperature = 293.15
);


/// @brief create solid material
/// @param compound compound in catima format, {a, z, stoichiomatric}
/// @param thickness thickness in mg/cm^2
/// @returns solid material in catima format
/// Example usage:
/// @code{.cpp}
/// catima::Material CD2 = SolidMaterial({{12,6,1}, {2,1,2}}, 9.53e-3);
/// @endcode
catima::Material SolidMaterial(
	std::initializer_list<std::array<double,3>> compound,
	double thickness
);


using ParticleList = std::vector<Particle>;

};	//	namespace easyparticle

// Preserve the kinematics API for legacy callers.
#include "kinematics.h"

#endif	// __PARTICLE_H__
