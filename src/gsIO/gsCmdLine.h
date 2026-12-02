/** @file gsCmdLine.h

    @brief Provides input command line arguments.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): A. Mantzaflaris, S. Takacs
*/

#pragma once

#include <gsCore/gsForwardDeclarations.h>
#include <gsIO/gsOptionList.h>

namespace gismo
{

// Forward declaration
class gsCmdLinePrivate;

/**
 *  @brief Class for command-line argument parsing
 *
 *  A typical setup looks as follows:
 *
 *  \code{.cpp}
 *  int main( int argc, char** argv )
 *  {
 *      std::string name("G+SMO");
 *
 *      gsCmdLine cmd("This is my hello world example."); // Constructor
 *
 *      cmd.addString("n", "name", "Your name", name);
 *      // Here more of the addXxxx member functions might follow...
 *
 *      // AFTER all options have been registered with the addXxxx functions,
 *      // we parse the command line. If the return value is false, we exit.
 *      // At this point, the variable "name" is updated to the value given
 *      // by the user.
 *      try { cmd.getValues(argc, argv); } catch(int rv) { return rv; }
 *
 *      // Here, no more of the addXxxx function are allowed to follow.
 *
 *      // If everything was fine, we proceed:
 *      gsInfo << "Hello " << name << "!\n";
 *      return 0;
 *  }
 *  \endcode
 *
 *  Arguments meant for another library that parses its own options are put
 *  after a stand-alone "--": \a getValues skips the options that follow it,
 *  and \a passThrough then hands exactly those arguments on. A plain string
 *  (\a addPlainString) is the exception: if it is not given before the "--",
 *  \a getValues takes the first argument after the "--" as its value, and
 *  \a passThrough still hands that argument on. For example
 *  @code{.cpp}
 *  try { cmd.getValues(argc, argv); } catch (int rv) { return rv; }
 *  cmd.passThrough(argc, argv);   // argc/argv now hold the program name and what followed "--"
 *  PetscCall(PetscInitialize(&argc, &argv, nullptr, nullptr));
 *  @endcode
 *
 *  \ingroup IO
 */
class GISMO_EXPORT gsCmdLine : public gsOptionList //TODO: better name: gsCmdOptionList
{
    typedef index_t intVal_t;

public:
    ///
    /// @brief Command line constructor. Defines how the arguments will be
    /// parsed.
    ///
    /// @param message        The message to be used in the usage output.
    /// @param delimiter      The character that is used to separate
    ///                       the argument flag/name from the value.
    ///                       Defaults to ' ' (space).
    /// @param helpAndVersion Whether or not to create the Help and
    ///                       Version switches. Defaults to true.
    ///
    /// The options that are allowed in the command line have to be defined
    /// using the member functions \a addInt, \a addMultiInt, \a addReal,
    /// \a addMultiReal, \a addString, \a addMultiString, \a addSwitch and
    /// \a addPlainString. Finally, the parsing is invoked
    /// by calling \a getValues.
    gsCmdLine(const std::string& message,
              const char delimiter = ' ',
              bool helpAndVersion = true);

    /// @brief Register an int option for the command line
    ///
    /// @param flag       One character flag for using the option.
    ///                   If empty, no such flag can be used.
    /// @param name       Long form of the flag.
    /// @param desc       Description (printed if --help is invoked)
    /// @param value      This should be a non-const variable, initialized
    ///                   with the default value. When \a getValues is
    ///                   invoked and the user provided a value, it is
    ///                   written to that variable.
    ///
    /// If the flag is "n", the user might call "-n 10" at the command line.
    /// It the name is "size", the user might call "--size 10" at the command line.
    void addInt(const std::string& flag,
                const std::string& name,
                const std::string& desc,
                intVal_t         & value); //TODO: rename as argInt

    /// Second version: unbinded integer command-line argument
    void addNewInt(const std::string& flag,
                   const std::string& name,
                   const std::string& desc,
                   intVal_t          value) //TODO: rename as addInt
    {
        gsOptionList::addInt(name, desc, value); //add new option
        addInt(flag, name, desc, getIntRef(name) );    //bind cmd arg
    }

    // Third (inherited) version: add int option which is NOT a
    // command-line argument
    using gsOptionList::addInt;

    /// @brief Register an int option for the command line, which can be assigned more than once
    ///
    /// @param flag       One character flag for using the option.
    ///                   If empty, no such flag can be used.
    /// @param name       Long form of the flag.
    /// @param desc       Description (printed if --help is invoked)
    /// @param value      This should be a non-const vector. When \a getValues is
    ///                   invoked, the vector is filled with that values. Pre-existing
    ///                   values are kept only if the option has been used zero times.
    ///
    /// If the flag is "n", the user might call "-n 10" at the command line.
    /// It the name is "size", the user might call "--size 10" at the command line.
    void addMultiInt(const std::string    & flag,
                     const std::string    & name,
                     const std::string    & desc,
                     std::vector<intVal_t>& value);

    //using gsOptionList::addMultiInt;
        
    /// @brief Register a real option for the command line
    ///
    /// @param flag       One character flag for using the option.
    ///                   If empty, no such flag can be used
    /// @param name       Long form of the flag
    /// @param desc       Description (printed if --help is invoked)
    /// @param value      This should be a non-const variable, initialized
    ///                   with the default value. When \a getValues is
    ///                   invoked and the user provided a value, it is
    ///                   written to that variable.
    ///
    /// If the flag is "t", the user might call "-t .5" at the command line.
    /// It the name is "tau", the user might call "--tau .5" at the command line.
    void addReal(const std::string& flag,
                 const std::string& name,
                 const std::string& desc,
                 real_t           & value);
    
    //using gsOptionList::addReal;

    /// @brief Register a real option for the command line, which can be assigned more than once
    ///
    /// @param flag       One character flag for using the option.
    ///                   If empty, no such flag can be used.
    /// @param name       Long form of the flag.
    /// @param desc       Description (printed if --help is invoked)
    /// @param value      This should be a non-const vector. When \a getValues is
    ///                   invoked, the vector is filled with that values. Pre-existing
    ///                   values are kept only if the option has been used zero times.
    ///
    /// If the flag is "t", the user might call "-t .5" at the command line.
    /// It the name is "tau", the user might call "--tau .5" at the command line.
    void addMultiReal(const std::string  & flag,
                      const std::string  & name,
                      const std::string  & desc,
                      std::vector<real_t>& value);

    //using gsOptionList::addMultiReal;

    /// @brief Register a string option for the command line
    ///
    /// @param flag       One character flag for using the option.
    ///                   If empty, no such flag can be used.
    /// @param name       Long form of the flag.
    /// @param desc       Description (printed if --help is invoked)
    /// @param value      This should be a non-const variable, initialized
    ///                   with the default value. When \a getValues is
    ///                   invoked and the user provided a value, it is
    ///                   written to that variable.
    ///
    /// If the flag is "f", the user might call "-f foo.xml" at the command line.
    /// If the name is "file", the user might call "--file foo.xml" at the command line.
    void addString(const std::string& flag,
                   const std::string& name,
                   const std::string& desc,
                   std::string      & value);

    //using gsOptionList::addString;

    /// @brief Register a string option for the command line, which can be assigned more than once
    ///
    /// @param flag       One character flag for using the option.
    ///                   If empty, no such flag can be used.
    /// @param name       Long form of the flag.
    /// @param desc       Description (printed if --help is invoked)
    /// @param value      This should be a non-const vector. When \a getValues is
    ///                   invoked, the vector is filled with that values. Pre-existing
    ///                   values are kept only if the option has been used zero times.
    ///
    /// If the flag is "f", the user might call "-f foo.xml" at the command line.
    /// If the name is "file", the user might call "--file foo.xml" at the command line.
    void addMultiString(const std::string      & flag,
                       const std::string       & name,
                       const std::string       & desc,
                       std::vector<std::string>& value);

    //using gsOptionList::addMultiString;

    /// @brief Register a switch option for the command line
    ///
    /// @param flag       One character flag for using the option.
    ///                   If empty, no such flag can be used.
    /// @param name       Long form of the flag.
    /// @param desc       Description (printed if --help is invoked)
    /// @param value      This should be a non-const bool variable.
    ///                   When \ref getValues is invoked and the user
    ///                   has added the switch on the command line,
    ///                   the \a value is toggled (i.e. if false it
    ///                   becomes true, if true it becomes false)
    ///
    /// If the flag is "l", the user might call "-l" at the command line.
    /// If the name is "log", the user might call "--log" at the command line.
    void addSwitch(const std::string& flag,
                   const std::string& name,
                   const std::string& desc,
                   bool             & value);

    /// @brief Register a switch option for the command line without flag
    ///
    /// \see gsCmdLine::addSwitch
    ///
    void addSwitch(const std::string& name,
                   const std::string& desc,
                   bool             & value)
    {
        gsOptionList::addSwitch(name, desc, value); //add new option
        addSwitch("",name,desc,value);
    }

    /// @brief Register a string parameter that has to be given directly (not
    /// as an option, i.e., not after a flag starting with "-" or "--")
    ///
    /// @param name       Name of the option.
    /// @param desc       Description (printed if --help is invoked)
    /// @param value      This should be a non-const variable. When
    ///                   \a getValues is invoked, the user-provided value
    ///                   is written to that variable.
    ///
    /// You must not declare more than one plain string.
    void addPlainString(const std::string& name,
                        const std::string& desc,
                        std::string      & value);

    /// @brief Parses the command line based on the specified parameters
    ///
    /// The specification has to be done using \a addInt, \a addMultiInt,
    /// \a addReal, \a addMultiReal, \a addString, \a addMultiString,
    /// \a addSwitch and \a addPlainString before calling
    /// this member function.
    ///
    /// The parameters \a argc and \a argv are those of the main function.
    ///
    /// If the parsing did non succeed, the function throws.
    void getValues(int argc, char *argv[]);

    /// @brief Rewrites \a argc and \a argv to the program name followed by
    /// the arguments after the first stand-alone "--"
    ///
    /// Afterwards \a argv[0] is the program name, \a argv[1..argc-1] are the
    /// arguments that followed the first "--" in their original order, and
    /// \a argv[argc] is \c nullptr. Without a "--" only the program name
    /// remains (\a argc == 1). If \a argc < 1 nothing is changed. Only the
    /// first "--" separates; later ones are ordinary arguments and are passed
    /// on verbatim. The option "--ignore_rest" is not recognised.
    ///
    /// Only the pointers are permuted: nothing is allocated and the strings
    /// stay owned by the caller. \a argv must have room for \a argc + 1
    /// entries, as the \a argv of \c main has.
    ///
    /// Call it once, after \a getValues, which needs the full command line.
    /// A second call finds no "--" any more and leaves only the program
    /// name. It is static and holds no parser state.
    ///
    /// @warning Once \a getValues has seen a "--", every later gsCmdLine
    /// parse in the same process skips all its options as well: the
    /// underlying parser keeps that state process-wide and never resets it.
    ///
    /// Complexity: O(argc).
    static void passThrough(int & argc, char * argv[]);

    /// Prints the version information
    static void printVersion();

    /// Returns the program's description (as specified in the constructor)
    std::string& getMessage();

    /// Parses the command line and returns true iff everything is okey.
    /// This function should be called *after* the parameters have been registered.
    ///
    /// If the user has invoked --help or --version, the result is true.
    bool valid(int argc, char *argv[]) const;

    /// Sets exception handling (true/false)
    void setExceptionHandling(const bool state);

    /// Gets the exception handling status (true/false)
    bool getExceptionHandling() const;

    // Destructor
    ~gsCmdLine();

private:
    /// Writes all given options (as specified by \a addInt, \a addReal,
    /// \a addString or \a addSwitch or \a addPlainString) into the
    /// gsOptionList base object.
    void updateOptionList();

private:

    gsCmdLinePrivate * my;

}; // class gsCmdLine

#ifdef GISMO_WITH_PYBIND11

  /**
   * @brief Initializes the Python wrapper for the class: gsCmdLine
   */
  void pybind11_init_gsCmdLine(pybind11::module &m);

#endif // GISMO_WITH_PYBIND11

namespace internal
{

template<>
class GISMO_EXPORT gsXml<gsCmdLine> : public gsXml<gsOptionList> { };

}

} // namespace gismo
