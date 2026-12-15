#ifndef __NUCLEAR_DATA_H__
#define __NUCLEAR_DATA_H__

#include <string>
#include <iostream>

namespace easyparticle {

struct NuclearData {
	int z;
	int a;
	double atomic_mass_u;
	std::string name;
};


inline std::istream &operator>>(std::istream &is, NuclearData &nuclear) {
	is >> nuclear.z >> nuclear.a >> nuclear.name >> nuclear.atomic_mass_u;
	return is;
}

inline std::ostream &operator<<(std::ostream &os, const NuclearData &nuclear) {
	os << nuclear.z << " " << nuclear.a << " " << nuclear.name << " " << nuclear.atomic_mass_u;
	return os;
}


/// @brief get nuclear data from atomic mass number and atomic number
/// @param[in] z atomic number
/// @param[in] a atomic mass number
/// @param[in] q charge
/// @returns nuclear data
NuclearData GetNuclear(int z, int a);


/// @brief get atomic mass from A and Z
/// @param[in] z atomic number
/// @param[in] a atomic mass number
/// @returns mass in MeV/c^2
double GetAtomicMass(int z, int a);

/// @brief get atomic mass in unit from A and Z
/// @param[in] z atomic number
/// @param[in] a atomic mass number
/// @returns mass in atomic mass unit
double GetAtomicMassInUnit(int z, int a);


/// @brief get bare nuclear mass from A and Z
/// @param[in] z atomic number
/// @param[in] a atomic mass number
/// @param[in] q charge
/// @returns mass in MeV/c^2
double GetMass(int z, int a);


/// @brief get bare nuclear mass in unit of atomic mass unit from A and Z
/// @param[in] z atomic number
/// @param[in] a atomic mass number
/// @param[in] q charge
/// @returns mass in atomic mass unit
double GetMassInUnit(int z, int a);

extern const NuclearData nuclear_data[];

}	// namespace easyparticle

#endif // __NUCLEAR_DATA_H__
