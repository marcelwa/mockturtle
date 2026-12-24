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
  \file write_blif.hpp
  \brief Write networks to BLIF format

  \author Heinz Riener
  \author Mathias Soeken
  \author Max Austin
  \author Siang-Yun (Sonia) Lee
*/

#pragma once

#include "../networks/sequential.hpp"
#include "../traits.hpp"
#include "../utils/node_map.hpp"
#include "../views/topo_view.hpp"

#include <kitty/constructors.hpp>
#include <kitty/isop.hpp>
#include <kitty/operations.hpp>
#include <kitty/print.hpp>

#include <fmt/format.h>

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace mockturtle
{

struct write_blif_params
{
  /**
    * ## `ps.rename_ri_using_node`
    * 
    * Rename registers using node name if `rename_ri_using_node` is set to 1 ( default: 0 )
    * 
    * A register is represented by a `ro_to_ri` mapping:
    * 
    * ```
    *  ri_node --> ro_signal
    * ```
    * where `ri_node` is the register input (a combinational output node), and `ro_signal` is 
    * the register output (a combinational input signal).
    * 
    * If `rename_ri_using_node` is set to 1, then `ri_node` will be renamed (from its default 
    * name) using the node name. We write the following to the BLIF file:
    * 
    * ```
    * .latch ri_node ro_signal
    * ```
    * 
    * Otherwise, if `rename_ri_using_node` is set to 1, `ri_node` will be named by its default 
    * name, `li_<idx>`, where `idx` is the index of the register (based on the definition order 
    * when calling `create_ro`). Then we write:
    * 
    * ```
    * .latch li_<idx> ro_signal
    * .names ri_node li_<idx>
    * 1 1
    * ```
   */
  uint32_t rename_ri_using_node = 0u;
};

namespace detail
{

/* Assigns every node and combinational output the name it has in the BLIF file.
 *
 * BLIF connects signals by name, so distinct signals must not share one. Names from a `names_view`
 * take precedence over generated names. A gate without a name takes the name of a primary output
 * that it drives, which saves the buffer between the two.
 */
template<class Ntk>
struct blif_names
{
  using node = typename Ntk::node;
  using signal = typename Ntk::signal;

  explicit blif_names( Ntk const& ntk, bool rename_ri_using_node )
      : nodes( ntk )
  {
    auto const c0 = ntk.get_constant( false );
    auto const c1 = ntk.get_constant( true );
    bool const two_constants = ntk.get_node( c0 ) != ntk.get_node( c1 );
    nodes[ntk.get_node( c0 )] = "new_n0";
    drivers.emplace( "new_n0", c0 );
    if ( two_constants )
    {
      nodes[ntk.get_node( c1 )] = "new_n1";
      drivers.emplace( "new_n1", c1 );
    }

    uint32_t num_registers{ 0 };
    if constexpr ( has_num_registers_v<Ntk> )
    {
      num_registers = ntk.num_registers();
    }
    uint32_t const num_pis = ntk.num_cis() - num_registers;
    uint32_t const num_pos = ntk.num_cos() - num_registers;
    outputs.resize( ntk.num_cos() );

    /* names given by the user */
    if constexpr ( has_has_name_v<Ntk> && has_get_name_v<Ntk> )
    {
      ntk.foreach_ci( [&]( auto const& n ) {
        if ( auto const s = ntk.make_signal( n ); ntk.has_name( s ) )
        {
          nodes[n] = define( ntk.get_name( s ), s );
        }
      } );
    }
    if constexpr ( has_has_output_name_v<Ntk> && has_get_output_name_v<Ntk> )
    {
      ntk.foreach_co( [&]( auto const& f, auto index ) {
        if ( ntk.has_output_name( index ) )
        {
          outputs[index] = define( ntk.get_output_name( index ), f );
        }
      } );
    }
    if constexpr ( has_has_name_v<Ntk> && has_get_name_v<Ntk> )
    {
      ntk.foreach_gate( [&]( auto const& n ) {
        auto const s = ntk.make_signal( n );
        if ( !ntk.has_name( s ) )
        {
          return;
        }
        /* names of gates are not part of the interface, so unusable ones are replaced */
        if ( auto const name = ntk.get_name( s ); is_valid( name ) && drivers.emplace( name, s ).first->second == s )
        {
          nodes[n] = name;
        }
      } );
    }

    /* generated names */
    ntk.foreach_ci( [&]( auto const& n, auto index ) {
      if ( nodes[n].empty() )
      {
        nodes[n] = generate( fmt::format( "{}{}", index < num_pis ? "pi" : "new_n", n ), ntk.make_signal( n ) );
      }
    } );
    ntk.foreach_co( [&]( auto const& f, auto index ) {
      if ( index < num_pos && outputs[index].empty() )
      {
        outputs[index] = generate( fmt::format( "po{}", index ), f );
      }
    } );
    ntk.foreach_co( [&]( auto const& f, auto index ) {
      auto const n = ntk.get_node( f );
      if ( index < num_pos && !ntk.is_complemented( f ) && nodes[n].empty() )
      {
        nodes[n] = outputs[index];
      }
    } );
    ntk.foreach_gate( [&]( auto const& n ) {
      if ( nodes[n].empty() )
      {
        nodes[n] = generate( fmt::format( "new_n{}", n ), ntk.make_signal( n ) );
      }
    } );
    ntk.foreach_co( [&]( auto const& f, auto index ) {
      if ( outputs[index].empty() ) /* the signal f is a RI */
      {
        outputs[index] = rename_ri_using_node && !ntk.is_complemented( f )
                             ? nodes[ntk.get_node( f )]
                             : generate( fmt::format( "li{}", index - num_pos ), f );
      }
    } );
  }

  node_map<std::string, Ntk> nodes;
  std::vector<std::string> outputs;

private:
  static bool is_valid( std::string const& name )
  {
    return !name.empty() && std::none_of( name.begin(), name.end(), []( char c ) {
      auto const byte = static_cast<unsigned char>( c );
      return byte <= 0x20 || byte == 0x7f || c == '#' || c == '\\';
    } );
  }

  std::string define( std::string const& name, signal const& driver )
  {
    if ( !is_valid( name ) )
    {
      throw std::invalid_argument( fmt::format( "invalid BLIF interface name '{}'", name ) );
    }
    if ( !( drivers.emplace( name, driver ).first->second == driver ) )
    {
      throw std::invalid_argument( fmt::format( "BLIF interface name '{}' has conflicting drivers", name ) );
    }
    return name;
  }

  std::string generate( std::string name, signal const& driver )
  {
    while ( !drivers.emplace( name, driver ).second )
    {
      name += '_';
    }
    return name;
  }

  std::unordered_map<std::string, signal> drivers;
};

template<class Ntk>
void write_blif( Ntk const& ntk, blif_names<Ntk> const& names, std::ostream& os )
{
  uint32_t num_latches{ 0 };
  if constexpr ( has_num_registers_v<Ntk> )
  {
    num_latches = ntk.num_registers();
  }

  topo_view topo_ntk{ ntk };
  uint32_t const num_pos = topo_ntk.num_cos() - num_latches;

  /* write model */
  os << ".model top\n";

  /* write inputs */
  if ( topo_ntk.num_pis() > 0u )
  {
    os << ".inputs ";
    topo_ntk.foreach_ci( [&]( auto const& n, auto index ) {
      if ( index < topo_ntk.num_cis() - num_latches )
      {
        os << names.nodes[n] << ' ';
      }
    } );
    os << "\n";
  }

  /* write outputs */
  if ( topo_ntk.num_pos() > 0u )
  {
    os << ".outputs ";
    for ( auto index = 0u; index < num_pos; ++index )
    {
      os << names.outputs[index] << ' ';
    }
    os << "\n";
  }

  /* write latches */
  if constexpr ( has_num_registers_v<Ntk> )
  {
    for ( auto i = 0u; i < num_latches; ++i )
    {
      register_t const latch_info = topo_ntk.register_at( i );
      os << fmt::format( ".latch {} {} {} {} {}\n", names.outputs[num_pos + i], names.nodes[topo_ntk.ro_at( i )], latch_info.type, latch_info.control, register_init::sanitize( latch_info.init ) );
    }
  }

  /* write constants */
  os << ".names new_n0\n";
  os << "0\n";

  if ( topo_ntk.get_node( topo_ntk.get_constant( false ) ) != topo_ntk.get_node( topo_ntk.get_constant( true ) ) )
  {
    os << ".names new_n1\n";
    os << "1\n";
  }

  /* write nodes */
  topo_ntk.foreach_node( [&]( auto const& n ) {
    if ( topo_ntk.is_constant( n ) || topo_ntk.is_ci( n ) )
      return; /* continue */

    auto const cubes = isop( topo_ntk.node_function( n ) );
    if ( cubes.empty() ) /* constants */
    {
      os << fmt::format( ".names {}\n0\n", names.nodes[n] );
      return;
    }

    os << ".names ";
    topo_ntk.foreach_fanin( n, [&]( auto const& f ) {
      os << names.nodes[topo_ntk.get_node( f )] << ' ';
    } );
    os << names.nodes[n] << '\n';

    for ( auto cube : cubes )
    {
      topo_ntk.foreach_fanin( n, [&]( auto const& f, auto index ) {
        if ( cube.get_mask( index ) && topo_ntk.is_complemented( f ) )
          cube.flip_bit( index );
      } );

      cube.print( topo_ntk.fanin_size( n ), os );
      os << " 1\n";
    }
  } );

  /* connect the outputs and register inputs whose name differs from that of their driver */
  std::unordered_set<std::string> connected;
  topo_ntk.foreach_co( [&]( auto const& f, auto index ) {
    auto const& node_name = names.nodes[topo_ntk.get_node( f )];
    auto const& output_name = names.outputs[index];
    if ( node_name != output_name && connected.insert( output_name ).second )
    {
      os << fmt::format( ".names {} {}\n{} 1\n", node_name, output_name, topo_ntk.is_complemented( f ) ? "0" : "1" );
    }
  } );

  os << ".end\n";
  os << std::flush;
}

} // namespace detail

/*! \brief Writes network in BLIF format into output stream
 *
 * An overloaded variant exists that writes the network into a file.
 *
 * Names from a `names_view` are kept for inputs, outputs, and registers, and for gates as long as
 * they are unique. Other signals get generated names that differ from all of these.
 *
 * Throws `std::invalid_argument` if the name of an input, output, or register cannot be written in
 * BLIF or belongs to two different signals. `new_n0` and `new_n1` are reserved for the constants.
 *
 * **Required network functions:**
 * - `fanin_size`
 * - `foreach_fanin`
 * - `foreach_pi`
 * - `foreach_po`
 * - `get_node`
 * - `is_constant`
 * - `is_pi`
 * - `node_function`
 * - `node_to_index`
 * - `num_pis`
 * - `num_pos`
 *
 * \param ntk Network
 * \param os Output stream
 */
template<class Ntk>
void write_blif( Ntk const& ntk, std::ostream& os, write_blif_params const& ps = {} )
{
  static_assert( is_network_type_v<Ntk>, "Ntk is not a network type" );
  static_assert( has_fanin_size_v<Ntk>, "Ntk does not implement the fanin_size method" );
  static_assert( has_foreach_fanin_v<Ntk>, "Ntk does not implement the foreach_fanin method" );
  static_assert( has_foreach_pi_v<Ntk>, "Ntk does not implement the foreach_pi method" );
  static_assert( has_foreach_po_v<Ntk>, "Ntk does not implement the foreach_po method" );
  static_assert( has_is_constant_v<Ntk>, "Ntk does not implement the is_constant method" );
  static_assert( has_is_pi_v<Ntk>, "Ntk does not implement the is_pi method" );
  static_assert( has_get_node_v<Ntk>, "Ntk does not implement the get_node method" );
  static_assert( has_num_pis_v<Ntk>, "Ntk does not implement the num_pis method" );
  static_assert( has_num_pos_v<Ntk>, "Ntk does not implement the num_pos method" );
  static_assert( has_node_to_index_v<Ntk>, "Ntk does not implement the node_to_index method" );
  static_assert( has_node_function_v<Ntk>, "Ntk does not implement the node_function method" );

  detail::write_blif( ntk, detail::blif_names<Ntk>( ntk, ps.rename_ri_using_node ), os );
}

/*! \brief Writes network in BLIF format into a file
 *
 * See the `std::ostream` overload for names and for the exceptions, which are thrown before the
 * file is opened.
 *
 * **Required network functions:**
 * - `fanin_size`
 * - `foreach_fanin`
 * - `foreach_pi`
 * - `foreach_po`
 * - `get_node`
 * - `is_constant`
 * - `is_pi`
 * - `node_function`
 * - `node_to_index`
 * - `num_pis`
 * - `num_pos`
 *
 * \param ntk Network
 * \param filename Filename
 */
template<class Ntk>
void write_blif( Ntk const& ntk, std::string const& filename, write_blif_params const& ps = {} )
{
  detail::blif_names<Ntk> const names( ntk, ps.rename_ri_using_node );

  std::ofstream os( filename.c_str(), std::ofstream::out );
  detail::write_blif( ntk, names, os );
  os.close();
}

} /* namespace mockturtle */