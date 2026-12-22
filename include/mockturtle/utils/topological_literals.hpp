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
  \file topological_literals.hpp
  \brief Consecutive topological numbering of a network's nodes

  \author Marcel Walter
*/

#pragma once

#include "../traits.hpp"

#include <parallel_hashmap/phmap.h>

#include <cstdint>
#include <stdexcept>
#include <vector>

namespace mockturtle::detail
{

/*! \brief Numbers the nodes of a network the way literal-based formats require.
 *
 * The constant-0 node is 0, followed by the primary inputs, optionally the
 * register outputs, and the gates, without gaps and with each gate after its
 * fanins.
 * Gates keep their relative order where that is possible, such that a network
 * whose node indices already have this form is numbered by them.
 *
 * The network is only read; in particular, no traversal state is written.
 *
 * Throws `std::invalid_argument` if a gate or an output depends on a node that is
 * neither a gate nor a numbered input, e.g., in a view whose leaves do not cover
 * its root.
 *
 * **Required network functions:**
 * - `foreach_fanin`
 * - `foreach_gate`
 * - `foreach_pi`
 * - `foreach_po`
 * - `get_constant`
 * - `get_node`
 * - `is_complemented`
 */
template<class Ntk>
class topological_literals
{
public:
  using node = typename Ntk::node;
  using signal = typename Ntk::signal;

  /*! \param number_registers Whether to number register outputs and the fanin of register inputs */
  explicit topological_literals( Ntk const& ntk, bool number_registers = false )
      : _ntk( ntk )
  {
    _vars.emplace( ntk.get_node( ntk.get_constant( false ) ), 0u );
    ntk.foreach_pi( [&]( node const& n ) { append( n ); } );
    if constexpr ( has_foreach_ro_v<Ntk> )
    {
      if ( number_registers )
      {
        ntk.foreach_ro( [&]( node const& n ) { append( n ); } );
      }
    }

    ntk.foreach_gate( [&]( node const& n ) { visit( n ); } );

    /* outputs may refer to nodes that `foreach_gate` skips because they are dead */
    ntk.foreach_po( [&]( signal const& f ) { visit( ntk.get_node( f ) ); } );
    if constexpr ( has_foreach_ri_v<Ntk> )
    {
      if ( number_registers )
      {
        ntk.foreach_ri( [&]( signal const& f ) { visit( ntk.get_node( f ) ); } );
      }
    }
  }

  /*! \brief Returns twice the number of the signal's node, plus one if the signal is complemented. */
  uint32_t operator[]( signal const& f ) const
  {
    return 2u * _vars.at( _ntk.get_node( f ) ) + ( _ntk.is_complemented( f ) ? 1u : 0u );
  }

  /*! \brief Returns all gates by ascending number. */
  std::vector<node> const& gates() const
  {
    return _gates;
  }

private:
  void append( node const& n )
  {
    _vars[n] = _next++;
  }

  /* numbers `root` after its transitive fanin */
  void visit( node const& root )
  {
    std::vector<node> stack{ root };
    while ( !stack.empty() )
    {
      auto const n = stack.back();
      if ( _vars.contains( n ) )
      {
        stack.pop_back();
        continue;
      }

      bool is_gate = false;
      bool ready = true;
      _ntk.foreach_fanin( n, [&]( signal const& f ) {
        is_gate = true;
        if ( auto const child = _ntk.get_node( f ); !_vars.contains( child ) )
        {
          stack.push_back( child );
          ready = false;
        }
      } );
      if ( !is_gate )
      {
        throw std::invalid_argument( "a gate or an output depends on a node that is neither a gate nor an input" );
      }
      if ( ready )
      {
        append( n );
        _gates.push_back( n );
      }
    }
  }

private:
  Ntk const& _ntk;
  phmap::flat_hash_map<node, uint32_t> _vars;
  std::vector<node> _gates;
  uint32_t _next{ 1u };
};

} // namespace mockturtle::detail
