#include <catima/catima.h>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include "include/constants.h"
#include "include/nuclear_data.h"
#include "include/path_manager.h"
#include "include/particle.h"

constexpr double energy_output[4] = {
	194.11610256329004,
	190.26862653596302,
	188.33812261604783,
	186.39136051917055
};
constexpr double eps = 1e-3;

bool verbose = false;

void Check(bool condition, const char *message) {
	if (!condition) throw std::runtime_error(message);
}

void CheckTrackEnergyLoss() {
	using namespace easyparticle;
	constexpr double torr_to_pa = 101325.0 / 760.0;
	const double h2_density = 2.0 * GetAtomicMassInUnit(1, 1)
		* 760.0 * torr_to_pa / (gas_constant * 293.15) * 1e-6;
	auto h2 = GasMaterial({{1, 1, 2}}, 760.0, 0.1);
	const auto d2 = GasMaterial({{2, 1, 2}}, 760.0, 0.1);
	const auto warm_h2 = GasMaterial({{1, 1, 2}}, 760.0, 0.1, 586.30);
	Check(std::abs(h2.density() / h2_density - 1.0) < 1e-5, "H2 density");
	Check(std::abs(d2.density() / h2.density()
		- GetAtomicMassInUnit(1, 2) / GetAtomicMassInUnit(1, 1)) < 1e-12, "D2 density");
	Check(std::abs(warm_h2.density() / h2.density() - 0.5) < 1e-12, "Temperature scaling");

	Particle beam(4, 12, 1.0);
	const double mass_u = beam.Mass() / atomic_mass_unit;
	catima::Projectile projectile(mass_u, 4, 0, beam.KineticEnergy() / mass_u);
	const double range = catima::range(projectile, h2);
	Check(std::abs(beam.Range(h2) * 100.0 * h2.density() - range) < 1e-12,
		"Convert areal range to metres");
	h2.thickness(0.0);
	Check(beam.ResidualEnergy(h2) == 1.0, "Zero distance");
	h2.thickness(range * 1.01);
	Check(beam.ResidualEnergy(h2) == 0.0, "Past stopping range");

	bool reproduced = false;
	for (int i = 1; i < 100; ++i) {
		h2.thickness(range * i / 100.0);
		if (catima::energy_out(projectile, h2) != 0.0) continue;
		const double residual = beam.ResidualEnergy(h2);
		Check(residual > 0.0 && residual < 1.0, "Recover premature zero");
		const double remaining = catima::range(projectile(residual / mass_u), h2);
		Check(std::abs(remaining + h2.thickness() - range) < 1e-10 * range,
			"Recovered energy closes the range equation");
		beam.SetDirection(Eigen::Vector3d(1, 2, 3));
		Check(beam.ResidualEnergy(h2) == residual, "Tilted true distance");
		beam.SetDirection(-Eigen::Vector3d::UnitZ());
		Check(beam.ResidualEnergy(h2) == residual, "Backward true distance");
		reproduced = true;
		break;
	}
	Check(reproduced, "Find a premature CATIMA stop before the tabulated range");
}

int main(int, char **) {
	CheckTrackEnergyLoss();
	catima::Material window_material = easyparticle::SolidMaterial(
		{{1, 1, 14}, {12, 6, 14}, {14, 7, 4}, {16, 8, 4}},
		1422.312 * 1e-3
	);
	catima::Material ic_gas_material = easyparticle::GasMaterial(
		{{12, 6, 1}, {18, 9, 4}},
		200.0,
		0.035
	);
	catima::Material target_material = easyparticle::GasMaterial(
		{{1, 1, 2}},
		300.0,
		1.0
	);


	easyparticle::Particle carbon16(6, 16, 196.0);
	carbon16.LostKineticEnergy(window_material);
	double energy_ic = carbon16.KineticEnergy();
	if (verbose) {
		std::cout << "Energy ic difference = "
			<< fabs(energy_ic - energy_output[0]) << std::endl;
	}
	if (fabs(energy_ic - energy_output[0]) > eps) {
		std::cerr << "Energy ic difference = "
			<< fabs(energy_ic - energy_output[0]) << std::endl;
		return 1;
	}
	// kinetic energy after the IC gas
	carbon16.LostKineticEnergy(ic_gas_material);
	double energy_ic_exit = carbon16.KineticEnergy();
	if (verbose) {
		std::cout << "Energy ic exit difference = "
			<< fabs(energy_ic_exit - energy_output[1]) << std::endl;
	}
	if (fabs(energy_ic_exit - energy_output[1]) > eps) {
		std::cerr << "Energy ic exit difference = "
			<< fabs(energy_ic_exit - energy_output[1]) << std::endl;
		return 1;
	}
	// kinetic energy after the second IC window
	carbon16.LostKineticEnergy(window_material);
	double energy_post_ic = carbon16.KineticEnergy();
	if (verbose) {
		std::cout << "Energy post ic difference = "
			<< fabs(energy_post_ic - energy_output[2]) << std::endl;
	}
	if (fabs(energy_post_ic - energy_output[2]) > eps) {
		std::cerr << "Energy post ic difference = "
			<< fabs(energy_post_ic - energy_output[2]) << std::endl;
		return 1;
	}
	// kinetic energy after the AT-TPC window
	carbon16.LostKineticEnergy(window_material);
	double energy_start = carbon16.KineticEnergy();
	if (verbose) {
		std::cout << "Energy attpc difference = "
		<< fabs(energy_start - energy_output[3]) << std::endl;
	}
	if (fabs(energy_start - energy_output[3]) > eps) {
		std::cerr << "Energy attpc difference = "
			<< fabs(energy_start - energy_output[3]) << std::endl;
		return 1;
	}
	// kinetic energy after the AT-TPC gas
	const double mass_u = carbon16.Mass() / easyparticle::atomic_mass_unit;
	const catima::Projectile projectile(mass_u, 6, 0, energy_start / mass_u);
	const double expected = catima::energy_out(projectile, target_material) * mass_u;
	Check(std::abs(carbon16.ResidualEnergy(target_material) - expected) < 1e-10,
		"Mean residual energy agrees with CATIMA");
	auto tilted = carbon16;
	tilted.SetDirection(Eigen::Vector3d(1, 0, 2));
	auto slab = target_material;
	slab.thickness(slab.thickness() / std::cos(tilted.Polar()));
	const double expected_tilted = catima::energy_out(projectile, slab) * mass_u;
	Check(std::abs(tilted.LostKineticEnergy(target_material).KineticEnergy()
		- expected_tilted) < 1e-10, "Legacy slab incidence correction");
	carbon16.LostKineticEnergy(target_material);
	Check(std::abs(carbon16.KineticEnergy() - expected) < 1e-10,
		"Legacy normal incidence energy loss");

	return 0;
}
