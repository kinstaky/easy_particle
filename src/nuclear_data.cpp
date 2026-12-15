#include "include/nuclear_data.h"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <utility>
#include "include/constants.h"

namespace easyparticle {

#include "nuclear_data.inc"

double ElectronBindingEnergy(int z) {
	return 14.4381 * std::pow(z, 2.39) + 1.55468e-6*std::pow(z, 5.35);
}

double NuclearMass(double atomic_mass, int z) {
	return atomic_mass - z * electron_mass + ElectronBindingEnergy(z) * 1e-6;
}

NuclearData GetNuclear(int z, int a) {
	auto iter = std::lower_bound(
		std::begin(nuclear_data),
		std::end(nuclear_data),
		std::pair{z, a},
		[](const NuclearData &data, const auto &key) {
			return std::pair{data.z, data.a} < key;
		}
	);

	if (iter == std::end(nuclear_data) || iter->z != z || iter->a != a) {
		throw std::out_of_range("Nuclide not found");
	}

	return *iter;
}

double GetAtomicMass(int z, int a) {
	return GetNuclear(z, a).atomic_mass_u * atomic_mass_unit;
}


double GetAtomicMassInUnit(int z, int a) {
	return GetNuclear(z, a).atomic_mass_u;
}


double GetMass(int z, int a) {
	return NuclearMass(GetAtomicMass(z, a), z);
}


double GetMassInUnit(int z, int a) {
	return GetMass(z, a) / atomic_mass_unit;
}


}	// namespace easyparticle