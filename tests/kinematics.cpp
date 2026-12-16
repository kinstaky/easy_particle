#ifdef LEGACY_PARTICLE_HEADER
#include "particle.h"
#else
#include "kinematics.h"
#endif

#include <cmath>
#include <stdexcept>

using namespace easyparticle;

void Check(bool condition, const char *message) {
	if (!condition) throw std::runtime_error(message);
}

void CheckClosure(double energy, const Eigen::Vector3d &momentum,
	const Particle &first, const Particle &second
) {
	Check(std::abs(first.Energy() + second.Energy() - energy) < 1e-9, "Energy closure");
	Check((first.MomentumVector() + second.MomentumVector() - momentum).norm() < 1e-9,
		"Momentum closure");
	Check(first.Direction().allFinite() && second.Direction().allFinite(), "Finite directions");
}

template <typename Event>
void CheckForbidden(Event event, const Particle &first, const Particle &second) {
	const auto before_first = first;
	const auto before_second = second;
	try {
		event();
	} catch (const std::domain_error &) {
		Check(first.Energy() == before_first.Energy() && second.Energy() == before_second.Energy()
			&& first.MomentumVector() == before_first.MomentumVector()
			&& second.MomentumVector() == before_second.MomentumVector(), "Unchanged outputs");
		return;
	}
	throw std::runtime_error("Expected below-threshold rejection");
}

int main() {
	Particle beam(6, 16, 200.0), target(1, 1), first(6, 16), second(1, 1);
	Scatter(beam, target, Eigen::Vector3d::UnitZ(), first, second);
	CheckClosure(beam.Energy() + target.Mass(), beam.MomentumVector(), first, second);
	Check(second.Momentum() < 1e-9, "Forward elastic scattering leaves the target at rest");

	beam.SetDirection(Eigen::Vector3d(1, 2, -3));
	const Eigen::Vector3d transverse = DirectionVector(0.5 * std::acos(-1.0), 0.7);
	Scatter(beam, target, transverse, first, second);
	CheckClosure(beam.Energy() + target.Mass(), beam.MomentumVector(), first, second);
	const Eigen::Vector3d first_transverse = first.MomentumVector()
		- first.MomentumVector().dot(beam.Direction()) * beam.Direction();
	Check((first_transverse.normalized() - Rotate(beam.Direction(), transverse)).norm() < 1e-12,
		"Fragment0 follows the specified beam-local CM direction");

	beam.SetMass0(2.0).SetKineticEnergy(6.5);
	target.SetMass0(3.0);
	first.SetMass0(4.0);
	second.SetMass0(4.0);
	Scatter(beam, target, transverse, first, second);
	CheckClosure(beam.Energy() + target.Mass(), beam.MomentumVector(), first, second);
	Check((first.MomentumVector() - second.MomentumVector()).norm() < 1e-12,
		"Equal masses share the lab momentum at threshold");

	beam.SetKineticEnergy(6.49);
	CheckForbidden([&] { Scatter(beam, target, transverse, first, second); }, first, second);

	Particle parent(6, 16);
	parent.SetMass0(8.0);
	Breakup(parent, transverse, first, second);
	CheckClosure(parent.Energy(), parent.MomentumVector(), first, second);
	Check(first.Momentum() == 0.0 && second.Momentum() == 0.0, "Rest breakup at threshold");

	parent.SetMass0(9.0).SetKineticEnergy(1.0).SetDirection(beam.Direction());
	Breakup(parent, Eigen::Vector3d::UnitZ(), first, second);
	CheckClosure(parent.Energy(), parent.MomentumVector(), first, second);
	Breakup(parent, transverse, first, second);
	CheckClosure(parent.Energy(), parent.MomentumVector(), first, second);

	parent.SetMass0(7.99);
	CheckForbidden([&] { Breakup(parent, transverse, first, second); }, first, second);
}
