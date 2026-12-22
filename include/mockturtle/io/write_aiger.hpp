/* mockturtle: C++ logic network library
 * Copyright (C) 2018-2022  EPFL
 *
 * Permission is hereby granted, free of charge, to any person
 * obtaining a copy of this software and associated documentation
 * files (the "Software"), to deal in the Software without
 * restriction, including without limitation the rights to use,
 * copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the
 * Software is furnished to do so, subject to the following
 * conditions:
 *
 * The above copyright notice and this permission notice shall be
 * included in all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
 * EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES
 * OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
 * NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT
 * HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY,
 * WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
 * FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR
 * OTHER DEALINGS IN THE SOFTWARE.
 */

/*!
  \file write_aiger.hpp
  \brief Write networks to AIGER format

  \author Heinz Riener
  \author Siang-Yun (Sonia) Lee

  A detailed description of the (binary) AIGER format and its encoding is available at [1].

  [1] http://fmv.jku.at/aiger/
*/

#pragma once

#include "../networks/sequential.hpp"
#include "../traits.hpp"
#include "../utils/topological_literals.hpp"

#include <fmt/format.h>

#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace mockturtle
{

namespace detail
{

inline void encode( std::vector<unsigned char>& buffer, uint32_t lit )
{
  unsigned char ch;
  while ( lit & ~0x7f )
  {
    ch = ( lit & 0x7f ) | 0x80;
    buffer.push_back( ch );
    lit >>= 7;
  }
  ch = lit;
  buffer.push_back( ch );
}

/* numbers the nodes, throws if the binary AIGER format cannot represent the network */
template<typename Ntk>
topological_literals<Ntk> prepare_aiger( Ntk const& aig )
{
  if constexpr ( has_num_registers_v<Ntk> && has_foreach_ri_v<Ntk> && has_foreach_ro_v<Ntk> )
  {
    /* counted, because views may override `num_pis` and `num_pos` but not `num_cis` and `num_cos` */
    uint32_t num_ros = 0u;
    uint32_t num_ris = 0u;
    aig.foreach_ro( [&]( auto const& ) { ++num_ros; } );
    aig.foreach_ri( [&]( auto const& ) { ++num_ris; } );
    if ( num_ros != num_ris )
    {
      throw std::invalid_argument( fmt::format( "register outputs and register inputs must be paired, but the network has {} and {}", num_ros, num_ris ) );
    }
  }

  /* the symbol table holds one name per line */
  [[maybe_unused]] auto const check_name = []( std::string const& name, std::string const& kind, uint32_t index ) {
    if ( name.find_first_of( std::string{ '\n', '\r', '\0' } ) != std::string::npos )
    {
      throw std::invalid_argument( fmt::format( "the name of {} {} contains a line break or a null byte", kind, index ) );
    }
  };
  if constexpr ( has_has_name_v<Ntk> && has_get_name_v<Ntk> )
  {
    [[maybe_unused]] auto const check_node = [&]( auto const& n, std::string const& kind, uint32_t index ) {
      if ( auto const s = aig.make_signal( n ); aig.has_name( s ) )
      {
        check_name( aig.get_name( s ), kind, index );
      }
    };
    aig.foreach_pi( [&]( auto const& n, uint32_t index ) { check_node( n, "input", index ); } );
    if constexpr ( has_foreach_ro_v<Ntk> )
    {
      aig.foreach_ro( [&]( auto const& n, uint32_t index ) { check_node( n, "register", index ); } );
    }
  }
  if constexpr ( has_has_output_name_v<Ntk> && has_get_output_name_v<Ntk> )
  {
    aig.foreach_po( [&]( auto const&, uint32_t index ) {
      if ( aig.has_output_name( index ) )
      {
        check_name( aig.get_output_name( index ), "output", index );
      }
    } );
  }

  topological_literals<Ntk> literals( aig, true );
  if constexpr ( has_is_and_v<Ntk> )
  {
    for ( auto const& n : literals.gates() )
    {
      if ( !aig.is_and( n ) )
      {
        throw std::invalid_argument( "AIGER files can only represent AND gates" );
      }
    }
  }
  return literals;
}

template<typename Ntk>
void write_aiger( Ntk const& aig, topological_literals<Ntk> const& literals, std::ostream& os )
{
  /* a network type is treated as sequential if it can report and iterate registers */
  constexpr bool is_sequential = has_num_registers_v<Ntk> && has_foreach_ri_v<Ntk> && has_foreach_ro_v<Ntk>;

  using node = typename Ntk::node;
  using signal = typename Ntk::signal;

  uint32_t num_latches = 0u;
  if constexpr ( is_sequential )
  {
    num_latches = aig.num_registers();
  }
  else
  {
    assert( aig.is_combinational() && "Network has to be combinational" );
  }

  /* HEADER */
  auto const num_gates = static_cast<uint32_t>( literals.gates().size() );
  os << fmt::format( "aig {} {} {} {} {}\n", aig.num_pis() + num_latches + num_gates, aig.num_pis(), num_latches, aig.num_pos(), num_gates );

  /* LATCHES */
  if constexpr ( is_sequential )
  {
    aig.foreach_ri( [&]( signal const& f, uint32_t index ) {
      /* `aiger_reader` maps the AIGER reset value onto `register_t::init` as
         0 (ZERO), 1 (ONE), or -1 (NONDETERMINISTIC) narrowed to uint8_t.

         The reset value is always written explicitly.  An omitted reset value
         means 0 in the AIGER format, so leaving it out would silently turn an
         uninitialized register into a zero-initialized one.  A register whose
         reset is undefined is instead encoded the way the format prescribes:
         by repeating the latch's own current-state literal. */
      auto const init = aig.register_at( index ).init;
      uint32_t const reset = init == register_init::zero  ? 0u
                             : init == register_init::one ? 1u
                                                          : 2 * ( aig.num_pis() + index + 1u );

      os << fmt::format( "{} {}\n", literals[f], reset );
    } );
  }

  /* POs */
  aig.foreach_po( [&]( signal const& f ) {
    os << fmt::format( "{}\n", literals[f] );
  } );

  /* GATES */
  std::vector<unsigned char> buffer;
  uint32_t lit = 2 * ( aig.num_pis() + num_latches );
  for ( node const& n : literals.gates() )
  {
    lit += 2;

    std::array<uint32_t, 2u> fanins{};
    aig.foreach_fanin( n, [&]( signal const& fi, uint32_t index ) {
      fanins[index] = literals[fi];
    } );
    if ( fanins[0] > fanins[1] )
    {
      std::swap( fanins[0], fanins[1] );
    }

    assert( fanins[1] < lit );
    encode( buffer, lit - fanins[1] );
    encode( buffer, fanins[1] - fanins[0] );
  }

  for ( const auto& b : buffer )
  {
    os.put( b );
  }

  /* symbol table */
  if constexpr ( has_has_name_v<Ntk> && has_get_name_v<Ntk> )
  {
    aig.foreach_pi( [&]( node const& i, uint32_t index ) {
      if ( !aig.has_name( aig.make_signal( i ) ) )
        return;

      os << fmt::format( "i{} {}\n", index, aig.get_name( aig.make_signal( i ) ) );
    } );

    /* register outputs carry the latch names, mirroring `on_latch_name` */
    if constexpr ( is_sequential )
    {
      aig.foreach_ro( [&]( node const& i, uint32_t index ) {
        if ( !aig.has_name( aig.make_signal( i ) ) )
          return;

        os << fmt::format( "l{} {}\n", index, aig.get_name( aig.make_signal( i ) ) );
      } );
    }
  }
  if constexpr ( has_has_output_name_v<Ntk> && has_get_output_name_v<Ntk> )
  {
    aig.foreach_po( [&]( signal const& f, uint32_t index ) {
      if ( !aig.has_output_name( index ) )
        return;

      os << fmt::format( "o{} {}\n", index, aig.get_output_name( index ) );
    } );
  }

  /* COMMENT */
  os.put( 'c' );
}

} // namespace detail

/*! \brief Writes an AIG network in binary AIGER format into a file
 *
 * Sequential networks (e.g., `sequential<aig_network>`) are supported: their
 * registers are emitted as AIGER latches.  For a network type that does not
 * implement `foreach_ri`/`num_registers`, a latch count of 0 is written and the
 * network is asserted to be combinational.
 *
 * The binary AIGER format requires that variables `1..I` are the primary inputs,
 * variables `I+1..I+L` are the register outputs, and the gates follow without
 * gaps and in topological order.  Nodes are renumbered accordingly, so inputs
 * may have been created after gates, and the network may contain dead nodes.
 *
 * Throws `std::invalid_argument` if register outputs and register inputs are not
 * paired, if a name contains a line break or a null byte, if a gate is not an AND
 * gate, or if a gate depends on a node that is neither a gate nor an input.
 *
 * **Required network functions:**
 * - `num_cis`
 * - `num_cos`
 * - `foreach_gate`
 * - `foreach_fanin`
 * - `foreach_pi`
 * - `foreach_po`
 * - `get_node`
 * - `is_complemented`
 * - `get_constant`
 *
 * **Optional network functions (enable sequential support):**
 * - `num_registers`
 * - `foreach_ri`
 * - `foreach_ro`
 * - `register_at`
 *
 * \param aig AIG network
 * \param os Output stream
 */
template<typename Ntk>
inline void write_aiger( Ntk const& aig, std::ostream& os )
{
  static_assert( is_network_type_v<Ntk>, "Ntk is not a network type" );
  static_assert( has_num_cis_v<Ntk>, "Ntk does not implement the num_cis method" );
  static_assert( has_num_cos_v<Ntk>, "Ntk does not implement the num_cos method" );
  static_assert( has_foreach_gate_v<Ntk>, "Ntk does not implement the foreach_gate method" );
  static_assert( has_foreach_fanin_v<Ntk>, "Ntk does not implement the foreach_fanin method" );
  static_assert( has_foreach_po_v<Ntk>, "Ntk does not implement the foreach_po method" );
  static_assert( has_get_node_v<Ntk>, "Ntk does not implement the get_node method" );
  static_assert( has_is_complemented_v<Ntk>, "Ntk does not implement the is_complemented method" );

  detail::write_aiger( aig, detail::prepare_aiger( aig ), os );
}

/*! \brief Writes an AIG network in binary AIGER format into a file
 *
 * Sequential networks (e.g., `sequential<aig_network>`) are supported: their
 * registers are emitted as AIGER latches.  See the `std::ostream` overload for
 * the numbering of nodes and for the exceptions, which are thrown before the file
 * is opened.
 *
 * **Required network functions:**
 * - `num_cis`
 * - `num_cos`
 * - `foreach_gate`
 * - `foreach_fanin`
 * - `foreach_pi`
 * - `foreach_po`
 * - `get_node`
 * - `is_complemented`
 * - `get_constant`
 *
 * **Optional network functions (enable sequential support):**
 * - `num_registers`
 * - `foreach_ri`
 * - `foreach_ro`
 * - `register_at`
 *
 * \param aig AIG network
 * \param filename Filename
 */
template<typename Ntk>
inline void write_aiger( Ntk const& aig, std::string const& filename )
{
  auto const literals = detail::prepare_aiger( aig );

  std::ofstream os( filename.c_str(), std::ofstream::out | std::ofstream::binary );
  detail::write_aiger( aig, literals, os );
  os.close();
}

} /* namespace mockturtle */
