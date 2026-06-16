/**
*
*  @file paramsparser.h
*  Nemo2
* 
*   Copyright (C) 2006-2026 The Authors
*
*   This file is part of Nemo
*
*   Nemo is free software; you can redistribute it and/or modify
*   it under the terms of the GNU General Public License as published by
*   the Free Software Foundation; either version 2 of the License, or
*   (at your option) any later version.
*
*   Nemo is distributed in the hope that it will be useful,
*   but WITHOUT ANY WARRANTY; without even the implied warranty of
*   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
*   GNU General Public License for more details.
*
*   You should have received a copy of the GNU General Public License
*   along with this program; if not, write to the Free Software
*   Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
*
*  created on @date 09.05.2005
* 
*  @author fred
*/

#ifndef PARSER_H
#define PARSER_H

#include <iostream>
#include <vector>
#include <string>
#include <map>

using namespace std;

/**Sentinel char prepended to a parameter value whose macro(s) were preserved by the
   P() macro and must be expanded later, after the random seed has been set. It is
   stripped by Param::set() when the deferral is recorded. '\x01' (SOH) never appears
   in a text input file. See ParamsParser::parseMacroFunctionBlock and Param::set.*/
#define MACRO_PRESERVE_TAG '\x01'
class MacroCaller {

public:

  MacroCaller();
  virtual ~MacroCaller(){}

  virtual string call (string) = 0;
};
/**Provides interface to read input parameters from various sources and parses them. */
class ParamsParser {
  
public:
  
  ParamsParser(const char* name); // {_sname = name;}
  virtual ~ParamsParser(){}
  
  void setName(const char* name) {_sname = name;}
  
  map< string, string > get_inputParams() {return _inputParams;}
  map< string, vector< string > >& getParsedParameters(const char* stream_name);
  map< string, vector< string > >& getParsedParameters( ) {return _parsedParams;}
  map< string, string >& getParameters(const char* stream_name);
  map< string, string >& getParameters( ) {return _inputParams;}
  
  /**Read/parse params & args from a file or a string or an R object. 
    Params and their args are put in the _inputParams.*/
  virtual bool read(const char* stream) = 0;
  /**Builds the _parsedParams from the _inputParams.
    This defines rules of sequential, matricial params, etc.*/
  void        parse();
  static void getBlockArgument          (istream& IN, char& c, string& arg);
  static void getArguments              (string& arg_str, vector< string >& arg_vect);

  /** Macros */
  string      replaceMacro              (const string& arg);
  string      parseMacroFunctionBlock   (const string& in_arg);
  string      callMacro                 (const string& name, const string& argstr);
  /**Public entry point to expand macros in a string, used to expand macros that were
     preserved by P() once the random seed has been set (see SimRunner::expandPreservedMacros).*/
  string      expandMacros              (const string& arg) {return replaceMacro(arg);}
  vector<string> getMacroArgs           (const string& args, const int min_arg, const size_t max_arg, const string macro_name, const string syntax, bool lastArgIsSeparatorChar = true);
  string      getMacroSepParamChar      (const string& sep_in, const string macro_name);
  string      getMacroParamValue        (const string& str_in, const string& par_name, const string& macro_name);
  /** Macro "q" returns a quoted string. Useful to quote result of call to enclosed macro.*/
  string      quote                     (const string& argstr);
  /** Macro "c" returns a character-delimited string of atomic arguments. Can be passed as arguments to other macros.*/
  string      concat                    (const string& argstr);
  string      rep                       (const string& argstr);
  string      seq                       (const string& argstr);
  string      tempseq                   (const string& argstr);
  string      matrix                    (const string& argstr);
  string      diag_matrix               (const string& argstr);
  string      sym_matrix                (const string& argstr);
  string      runif                     (const string& argstr);
  string      rnorm                     (const string& argstr);
  string      rpoiss                    (const string& argstr);
  string      rbernoul                  (const string& argstr);
  string      rgamma                    (const string& argstr);
  string      rlognorm                  (const string& argstr);
  string      rexp                      (const string& argstr);
  string      sample                    (const string& argstr);
  string      sort                      (const string& argstr);
  string      round                     (const string& argstr);
  string      ceiling                   (const string& argstr);
  string      floor                     (const string& argstr);
  
protected:
  
  void reset_inputParams() {_inputParams.clear();}
  void add_inputParam (string& param, const string& arg) {_inputParams[param] = arg;}
  
private:
  /**Given a string positioned just after an opening '(', returns the index of the
     matching closing ')', accounting for nested parentheses. Returns string::npos if
     unbalanced. Used to capture the raw argument of a preserved P() macro.*/
  static size_t matchClosingParen (const string& s);

  /**Returns true if 's' contains a P() preserve-macro call, i.e. "P(" where 'P' begins a
     macro name (at the start of the string or right after a macro-name delimiter). Used to
     reject nested P(), which cannot be expanded correctly.*/
  static bool   containsPreserveMacro (const string& s);

  /**Set true by parseMacroFunctionBlock when a P() preserve-macro is encountered while
     parsing a parameter value; read and reset per-parameter in parse().*/
  bool _hasPreservedMacro = false;

  /**Attached file of stream name.*/
  const char* _sname;

  /**The whole, unparsed set of input parameters.*/
  map< string, string > _inputParams;

  /**The parsed set of simulation parameters after sequential parameters have been separated.*/
  map< string, vector< string > > _parsedParams;

  /**The macro table, mapping call name to caller.*/
  map< string, string (ParamsParser::* )(const string& )> _macroMap;
    
};

/**Read parameters from a text buffer. */
class StreamParser: public ParamsParser {
  
public:
  StreamParser(const char* stream) : ParamsParser(stream) {}
  virtual ~StreamParser(){}
  
  virtual bool   read                    (const char* stream);
  static  bool   removeComment           (istream& IN, int& l_count);
  static  bool   removeSpaceAndComment   (istream& IN, int& l_count, bool keepLast = false);
  virtual bool   readArguments           (istream& IN, int& l_count, string& args);
  static  string readUntilCharacter      (istream& IN, int& l_count, const char start_c, const char end_c);
  static  void   eatLine                 (istream& IN, int& l_count);
  void           replaceCR                (string& stream, const char rpl = '\n');


private:
  
};
#endif
