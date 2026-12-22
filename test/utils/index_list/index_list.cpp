#include <catch.hpp>

#include <kitty/static_truth_table.hpp>
#include <mockturtle/algorithms/simulation.hpp>
#include <mockturtle/networks/mig.hpp>
#include <mockturtle/networks/muxig.hpp>
#include <mockturtle/networks/sequential.hpp>
#include <mockturtle/networks/xag.hpp>
#include <mockturtle/utils/index_list/index_list.hpp>
#include <mockturtle/views/cut_view.hpp>

#include <stdexcept>

using namespace mockturtle;

TEST_CASE( "decode mig_index_list into mig_network", "[index_list]" )
{
  std::vector<uint32_t> const raw_list{ 4 | ( 1 << 8 ) | ( 2 << 16 ), 2, 4, 6, 10, 4, 8, 12 };
  mig_index_list mig_il{ raw_list };

  mig_network mig;
  decode( mig, mig_il );

  CHECK( mig.num_gates() == 2u );
  CHECK( mig.num_pis() == 4u );
  CHECK( mig.num_pos() == 1u );

  const auto tt = simulate<kitty::static_truth_table<4u>>( mig )[0];
  CHECK( tt._bits == 0xecc8 );
}

TEST_CASE( "encode mig_network into mig_index_list", "[index_list]" )
{
  mig_network mig;
  auto const a = mig.create_pi();
  auto const b = mig.create_pi();
  auto const c = mig.create_pi();
  auto const d = mig.create_pi();
  auto const t0 = mig.create_maj( a, b, c );
  auto const t1 = mig.create_maj( t0, b, d );
  mig.create_po( t1 );

  mig_index_list mig_il;
  encode( mig_il, mig );

  CHECK( mig_il.num_pis() == 4u );
  CHECK( mig_il.num_pos() == 1u );
  CHECK( mig_il.num_gates() == 2u );
  CHECK( mig_il.size() == 8u );
  CHECK( mig_il.raw() == std::vector<uint32_t>{ 4 | ( 1 << 8 ) | ( 2 << 16 ), 2, 4, 6, 4, 8, 10, 12 } );
  CHECK( to_index_list_string( mig_il ) == "{4 | 1 << 8 | 2 << 16, 2, 4, 6, 4, 8, 10, 12}" );
}

TEST_CASE( "decode xag_index_list into xag_network", "[index_list]" )
{
  std::vector<uint32_t> const raw_list{ 4 | ( 1 << 8 ) | ( 3 << 16 ), 2, 4, 6, 8, 12, 10, 14 };
  xag_index_list xag_il{ raw_list };

  xag_network xag;
  decode( xag, xag_il );

  CHECK( xag.num_gates() == 3u );
  CHECK( xag.num_pis() == 4u );
  CHECK( xag.num_pos() == 1u );

  const auto tt = simulate<kitty::static_truth_table<4u>>( xag )[0];
  CHECK( tt._bits == 0x7888 );
}

TEST_CASE( "encode xag_network into xag_index_list", "[index_list]" )
{
  xag_network xag;
  auto const a = xag.create_pi();
  auto const b = xag.create_pi();
  auto const c = xag.create_pi();
  auto const d = xag.create_pi();
  auto const t0 = xag.create_and( a, b );
  auto const t1 = xag.create_and( c, d );
  auto const t2 = xag.create_xor( t0, t1 );
  xag.create_po( t2 );

  xag_index_list xag_il;
  encode( xag_il, xag );

  CHECK( xag_il.num_pis() == 4u );
  CHECK( xag_il.num_pos() == 1u );
  CHECK( xag_il.num_gates() == 3u );
  CHECK( xag_il.size() == 8u );
  CHECK( xag_il.raw() == std::vector<uint32_t>{ 4 | ( 1 << 8 ) | ( 3 << 16 ), 2, 4, 6, 8, 12, 10, 14 } );
  CHECK( to_index_list_string( xag_il ) == "{4 | 1 << 8 | 3 << 16, 2, 4, 6, 8, 12, 10, 14}" );
}

TEST_CASE( "decode muxig_index_list into muxig_network", "[index_list]" )
{
  std::vector<uint32_t> const raw_list{ 4 | ( 1 << 8 ) | ( 2 << 16 ), 2, 4, 6, 10, 4, 8, 12 };
  muxig_index_list il{ raw_list };

  muxig_network ntk;
  decode( ntk, il );

  CHECK( ntk.num_gates() == 2u );
  CHECK( ntk.num_pis() == 4u );
  CHECK( ntk.num_pos() == 1u );

  const auto tt = simulate<kitty::static_truth_table<4u>>( ntk )[0];
  CHECK( tt._bits == 0xefc8 );
}

TEST_CASE( "encode networks that are not in index order", "[index_list]" )
{
  mig_network mig;
  {
    auto const a = mig.create_pi();
    auto const b = mig.create_pi();
    auto const t0 = mig.create_and( a, b );
    auto const c = mig.create_pi();
    mig.create_po( mig.create_maj( t0, !b, c ) );
    /* leaves a dead node behind and lets a gate precede its fanin */
    mig.substitute_node( mig.get_node( t0 ), mig.create_or( a, c ) );
  }
  mig_index_list mig_il;
  encode( mig_il, mig );
  mig_network mig_copy;
  decode( mig_copy, mig_il );

  CHECK( mig_il.num_gates() == 2u );
  CHECK( simulate<kitty::static_truth_table<3u>>( mig_copy )[0]._bits == 0xf2 ); /* <(a | c) !b c> */

  xag_network xag;
  {
    auto const a = xag.create_pi();
    auto const b = xag.create_pi();
    auto const t0 = xag.create_and( a, b );
    auto const c = xag.create_pi();
    xag.create_po( xag.create_xor( xag.create_and( t0, !c ), a ) );
    xag.substitute_node( xag.get_node( t0 ), xag.create_xor( a, b ) );
  }
  xag_index_list<true> xag_il;
  encode( xag_il, xag );
  xag_network xag_copy;
  decode( xag_copy, xag_il );

  CHECK( xag_il.num_gates() == 3u );
  CHECK( simulate<kitty::static_truth_table<3u>>( xag_copy )[0]._bits == 0xac ); /* ((a ^ b) & !c) ^ a */
}

TEST_CASE( "refuse to encode registers", "[index_list]" )
{
  sequential<xag_network> xag;
  auto const a = xag.create_pi();
  auto const ro = xag.create_ro();
  auto const f = xag.create_and( a, ro );
  xag.create_po( f );
  xag.create_ri( ro );

  xag_index_list xag_il;
  CHECK_THROWS_AS( encode( xag_il, xag ), std::invalid_argument );

  /* in a cut, the register output is a leaf like any other */
  xag_index_list cut_il;
  encode( cut_il, cut_view<sequential<xag_network>>( xag, std::vector<xag_network::signal>{ a, ro }, f ) );
  CHECK( cut_il.raw() == std::vector<uint32_t>{ 2 | ( 1 << 8 ) | ( 1 << 16 ), 2, 4, 6 } );
}

TEST_CASE( "refuse to encode a cut whose leaves do not cover its root", "[index_list]" )
{
  xag_network xag;
  auto const a = xag.create_pi();
  auto const b = xag.create_pi();
  auto const c = xag.create_pi();
  auto const root = xag.create_and( xag.create_and( a, b ), c );

  xag_index_list covered;
  encode( covered, cut_view<xag_network>( xag, std::vector<xag_network::signal>{ a, b, c }, root ) );
  CHECK( covered.num_gates() == 2u );

  xag_index_list uncovered;
  CHECK_THROWS_AS( encode( uncovered, cut_view<xag_network>( xag, std::vector<xag_network::signal>{ a, b }, root ) ), std::invalid_argument );
}
