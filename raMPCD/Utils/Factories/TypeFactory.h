#ifndef TYPEFACTORY_H
#define TYPEFACTORY_H

#include <string>
#include <unordered_map>
#include <functional>
#include <stdexcept>
#include <memory>

/*!
    @brief Registery-based factory class for initialising polymorphic types.

    @details A simple registering factory for polymorphic types. Uses a singleton pattern. For each base type TBase,
    creates a mapping between a string identifier and a creator function that creates a unique_ptr<TBase>. This allows
    for dynamic creation of polymorphic types as follows:
    `auto a = TypeFactory<BaseA>::instance().create("DerivedA1");`

    @tparam TBase The base type for which the factory is created.
 */
template <typename TBase>
class TypeFactory {
public:
    using CreatorFunc = std::function<std::unique_ptr<TBase>()>;

    /// @brief Gets a static instance of the factory
    static TypeFactory& instance() {
        static TypeFactory instance;
        return instance;
    }

    /// @brief Registers a given creator function (usually a lambda) for a type with the given name.
    void registerType(const std::string& typeName, CreatorFunc creator) {
        // check if the type is already registered
        if (creatorMap_.find(typeName) != creatorMap_.end()) {
            throw std::runtime_error("TypeFactory: Type '" + typeName + "' is already registered! Please use a different name.");
        }

        creatorMap_[typeName] = creator;
    }

    /// @brief Looks up a type by its name and creates an instance of it.
    std::unique_ptr<TBase> create(const std::string& typeName) {
        auto it = creatorMap_.find(typeName);
        if (it != creatorMap_.end()) {
            return (it->second)();  // Call the creator function to create an instance
        } else {
            throw std::runtime_error("TypeFactory: Type '" + typeName + "' not registered.");
        }
    }

    /// @brief Helper function to get a list of all registered type keys
    std::vector<std::string> getRegisteredTypes() const {
        std::vector<std::string> keys;
        for (const auto& pair : creatorMap_) {
            keys.push_back(pair.first);
        }
        return keys;
    }

private:
    std::unordered_map<std::string, CreatorFunc> creatorMap_;
};



#endif //TYPEFACTORY_H
