#ifndef TEXTWRITER_H
#define TEXTWRITER_H

#include <Utils/Factories/Registrar.h>
#include "IO/Output/Writers/IOutputWriter.h"

/*! @brief A generic writer for text output files.

    @details
    This output format writes data to a text file in a human-readable and easily parsable format.
    The general format is as follows:
    ```
    <header information (can be multiline)>
    # DATA BEGIN #
    Timestep    <step number>   Time    <time value>
    <The data for the timestep, tab-seperated values in rows>
    # TIMESTEP END #
    Timestep    <next step number>  Time    <next time value>
    ...
    ...
    ...
    # TIMESTEP END #
    # END OF DATA #
    ```
*/
class TextWriter : public IOutputWriter {
public:
    void writeHeader(std::ofstream& f, std::string header) override;
    void writeData(std::ofstream& f, size_t step, scal time, const OutputView &data) override;
    void writeFooter(std::ofstream& f) override;

    /// @brief Returns the file extension for this output writer (.dat)
    std::string getExtension() const override { return ".dat"; }

private:
    static Registrar<IOutputWriter, TextWriter> reg;  ///< Registration object for the factory
};

Registrar<IOutputWriter, TextWriter> TextWriter::reg("TextWriter");


#endif //TEXTWRITER_H
