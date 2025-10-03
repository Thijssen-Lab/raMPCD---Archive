#ifndef IOUTPUTWRITER_H
#define IOUTPUTWRITER_H

#include <string>
#include <fstream>

#include <Kokkos_Core.hpp>

#include "Utils/types.h"

using OutputView = Kokkos::View<scal**, Kokkos::HostSpace>;  ///< Type alias for the output format taken by writers. A host view of scalars

/// @brief Base class for output writers
class IOutputWriter {
public:
    /// @brief Optional virtual destructor
    virtual ~IOutputWriter() = default;

    /*!
        @brief Writes the header for the output file if appropriate.

        @param f The output file stream to write to.
     */
    virtual void writeHeader(std::ofstream& f, std::string header) = 0;

    /*!
        @brief Writes data to the output file for a given simulation step.

        @param f The output file stream to write to.
        @param step The current simulation step.
        @param time The current simulation time
        @param data The data to write, as a two-dimensional host view of scalars.

        @warning Note that this function works specifically on two-dimensional host views of scalars! You must ensure
        that any data provided is of this form.
     */
    virtual void writeData(std::ofstream& f, size_t step, scal time, const OutputView &data) = 0;

    /*!
        @brief Writes the footer for the output file if appropriate.

        @param f The output file stream to write to.
     */
    virtual void writeFooter(std::ofstream& f) = 0;

    /*!
        @brief Return the file extension used by this output writer (including the period).
        @return The file extension as a string, e.g., ".txt" or ".csv".
    */
    virtual std::string getExtension() const = 0;
};


#endif //IOUTPUTWRITER_H
