#ifndef REGISTRAR_H
#define REGISTRAR_H

#include "Utils/Factories/TypeFactory.h"

/*!
    @brief Registration helper class for registering derived types to the factory.

    @details Intended to be used by including as a private static member in the derived type class. ie;
    `private: ... static Registrar<BaseA, DerivedA1> reg;`

    @tparam TBase Base type that the derived type inherits from.
    @tparam TDerived Derived type that is being registered.
 */
template <typename TBase, typename TDerived>
class Registrar {
public:
    /*!
        @brief Constructor that registers the derived type with the factory.

        @param name Name under which the derived type will be registered.
    */
    Registrar(const std::string& name) {
        TypeFactory<TBase>::instance().registerType(
            name,
            []() {
                return std::make_unique<TDerived>();
            }
        );
    }
};

#endif //REGISTRAR_H
