#include "TextWriter.h"

/*!
    @brief Writes the header for the output file

    @param f The output file stream to write to
    @param header The header string to write to the file
*/
void TextWriter::writeHeader(std::ofstream& f, std::string header) {
    f << header << std::endl << std::endl;
    f << "# DATA BEGIN #" << std::endl;  // denote the header has ended
}

/*!
    @brief Writes a single timestep worth of data to the output file

    @param f The output file stream to write to
    @param step The current simulation step
    @param time The current simulation time
    @param data The data to write, as a two-dimensional host view of scalars. Will be written as (row, column).
*/
void TextWriter::writeData(std::ofstream& f, size_t step, scal time, const OutputView& data) {
    f << "Timestep\t" << std::to_string(step) << "\tTime\t" << std::to_string(time) << std::endl; // step number first

    // now iterate over the provided data and write it
    for (size_t row = 0; row < data.extent(0); ++row) {
        for (size_t col = 0; col < data.extent(1); ++col) {
            f << data(row, col);
            if (col < data.extent(1) - 1) {
                f << "\t"; // tab-separated values
            }
        }
        f << std::endl; // new line after each row
    }

    f << "# TIMESTEP END #" << std::endl; // denote the end of the timestep data
}

void TextWriter::writeFooter(std::ofstream& f) {
    f << "# END OF DATA #" << std::endl; // denote the end of the data
}
