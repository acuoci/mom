#[=======================================================================[.rst:
FindDictionaryParser
--------------------

Finds a prebuilt dictionary-parser tree (headers and static library).
dictionary-parser does not install a CMake package, so this module looks
for it in a source/build tree or in an install prefix.

Hints
^^^^^

``DICTIONARY_DIR``
  Root of the dictionary-parser tree: headers in ``include/``, library in
  ``build/`` (or ``lib/``).
``DictionaryParser_ROOT``
  Standard ``<PackageName>_ROOT`` prefix, searched as well.

If a target ``DictionaryParser::dictionary_parser`` already exists (for
example because a parent project added dictionary-parser with
``add_subdirectory``), it is used as it is and nothing is searched.

Result
^^^^^^

``DictionaryParser_FOUND``, ``DictionaryParser_VERSION``,
``DictionaryParser_INCLUDE_DIR``, ``DictionaryParser_LIBRARY`` and the
imported target ``DictionaryParser::dictionary_parser``.
#]=======================================================================]

include(FindPackageHandleStandardArgs)

if(TARGET DictionaryParser::dictionary_parser)
    set(DictionaryParser_FOUND TRUE)
    return()
endif()

# A new DICTIONARY_DIR invalidates the results cached by a previous search.
if(DEFINED _DictionaryParser_SEARCHED_DIR
   AND NOT "${DICTIONARY_DIR}" STREQUAL "${_DictionaryParser_SEARCHED_DIR}")
    unset(DictionaryParser_INCLUDE_DIR CACHE)
    unset(DictionaryParser_LIBRARY CACHE)
endif()
set(_DictionaryParser_SEARCHED_DIR "${DICTIONARY_DIR}" CACHE INTERNAL "")

set(_DictionaryParser_HINTS ${DICTIONARY_DIR} ${DictionaryParser_ROOT})

find_path(DictionaryParser_INCLUDE_DIR
    NAMES DictionaryVersion.h DictionaryTyped.h
    HINTS ${_DictionaryParser_HINTS}
    PATH_SUFFIXES include
    DOC "dictionary-parser include directory")

find_library(DictionaryParser_LIBRARY
    NAMES dictionary_parser
    HINTS ${_DictionaryParser_HINTS}
    PATH_SUFFIXES build build/Release lib
    DOC "dictionary-parser library")

if(DictionaryParser_INCLUDE_DIR AND EXISTS "${DictionaryParser_INCLUDE_DIR}/DictionaryVersion.h")
    file(STRINGS "${DictionaryParser_INCLUDE_DIR}/DictionaryVersion.h" _DictionaryParser_version_lines
        REGEX "^#define DICTIONARY_PARSER_VERSION_(MAJOR|MINOR|PATCH) [0-9]+$")
    set(_DictionaryParser_version "")
    foreach(_part MAJOR MINOR PATCH)
        string(REGEX MATCH "_${_part} ([0-9]+)" _match "${_DictionaryParser_version_lines}")
        list(APPEND _DictionaryParser_version "${CMAKE_MATCH_1}")
    endforeach()
    list(JOIN _DictionaryParser_version "." DictionaryParser_VERSION)
    unset(_DictionaryParser_version_lines)
    unset(_DictionaryParser_version)
    unset(_match)
endif()

find_package_handle_standard_args(DictionaryParser
    REQUIRED_VARS DictionaryParser_LIBRARY DictionaryParser_INCLUDE_DIR
    VERSION_VAR DictionaryParser_VERSION
    REASON_FAILURE_MESSAGE
        "Set DICTIONARY_DIR to the dictionary-parser tree (include/ and build/libdictionary_parser.a)")

if(DictionaryParser_FOUND)
    add_library(DictionaryParser::dictionary_parser UNKNOWN IMPORTED)
    set_target_properties(DictionaryParser::dictionary_parser PROPERTIES
        IMPORTED_LOCATION "${DictionaryParser_LIBRARY}"
        INTERFACE_INCLUDE_DIRECTORIES "${DictionaryParser_INCLUDE_DIR}"
        INTERFACE_COMPILE_FEATURES cxx_std_20)
endif()

mark_as_advanced(DictionaryParser_INCLUDE_DIR DictionaryParser_LIBRARY)
unset(_DictionaryParser_HINTS)
