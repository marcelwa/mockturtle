#include <catch.hpp>

#include <algorithm>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <kitty/dynamic_truth_table.hpp>
#include <lorina/blif.hpp>
#include <mockturtle/views/names_view.hpp>
#include <mockturtle/algorithms/simulation.hpp>
#include <mockturtle/io/write_blif.hpp>
#include <mockturtle/io/blif_reader.hpp>
#include <mockturtle/networks/aig.hpp>
#include <mockturtle/networks/klut.hpp>
#include <mockturtle/networks/sequential.hpp>

using namespace mockturtle;

template<class Ntk>
void blif_read_after_write_test( const Ntk& written_ntk, const write_blif_params& ps = {} )
{
  std::ostringstream out;

  write_blif( written_ntk, out, ps );

  Ntk read_ntk;
  std::istringstream in( out.str() );
  auto const ret = lorina::read_blif( in, blif_reader( read_ntk ) );

  CHECK( ret == lorina::return_code::success );

  CHECK( read_ntk.num_pis() == written_ntk.num_pis() );
  CHECK( read_ntk.num_pos() == written_ntk.num_pos() );

  if constexpr ( has_num_registers_v<Ntk> )
  {
    CHECK( read_ntk.num_registers() == written_ntk.num_registers() );  
  }

  /* check the names of the inputs and outputs */
  if constexpr ( has_get_name_v<Ntk> )
  {
    for ( auto i = 0u; i < read_ntk.num_pis(); ++i )
    {
      if ( read_ntk.has_name( read_ntk.pi_at(i) ) && written_ntk.has_name( read_ntk.pi_at(i) ) )
      {
        auto const read_pi_name = read_ntk.get_name( read_ntk.pi_at( i ) );
        auto const write_pi_name = written_ntk.get_name( written_ntk.pi_at( i ) );
        CHECK( read_pi_name == write_pi_name );
      }
    }

    for ( auto i = 0u; i < read_ntk.num_pos(); ++i )
    {
      if ( read_ntk.has_output_name( i ) && written_ntk.has_output_name( i ) )
      {
        auto const read_po_name = read_ntk.get_output_name( i );
        auto const write_po_name = written_ntk.get_output_name( i );
        CHECK( read_po_name == write_po_name );
      }
    }
  }
}

TEST_CASE( "write a simple combinational k-LUT into BLIF file", "[write_blif]" )
{
  klut_network klut;

  const auto a = klut.create_pi();
  const auto b = klut.create_pi();

  const auto f1 = klut.create_or( a, b );
  klut.create_po( f1 );

  CHECK( klut.num_gates() == 1 );
  CHECK( klut.num_pis() == 2 );
  CHECK( klut.num_pos() == 1 );

  std::ostringstream out;
  write_blif( klut, out );

  /* additional spaces at the end of .inputs and .outputs */
  CHECK( out.str() == ".model top\n"
                      ".inputs pi2 pi3 \n"
                      ".outputs po0 \n"
                      ".names new_n0\n"
                      "0\n"
                      ".names new_n1\n"
                      "1\n"
                      ".names pi2 pi3 po0\n"
                      "-1 1\n"
                      "1- 1\n"
                      ".end\n" );

  write_blif_params ps;
  ps.rename_ri_using_node = true;
  blif_read_after_write_test( klut, ps );
  ps.rename_ri_using_node = false;
  blif_read_after_write_test( klut, ps );
}

TEST_CASE( "write a k-LUT with dual outputs node into BLIF file", "[write_blif]" )
{
  klut_network klut;

  const auto a = klut.create_pi();
  const auto b = klut.create_pi();

  const auto f1 = klut.create_or( a, b );
  klut.create_po( f1 );
  klut.create_po( f1 );

  CHECK( klut.num_gates() == 1 );
  CHECK( klut.num_pis() == 2 );
  CHECK( klut.num_pos() == 2 );

  std::ostringstream out;
  write_blif( klut, out );

  /* additional spaces at the end of .inputs and .outputs */
  CHECK( out.str() == ".model top\n"
                      ".inputs pi2 pi3 \n"
                      ".outputs po0 po1 \n"
                      ".names new_n0\n"
                      "0\n"
                      ".names new_n1\n"
                      "1\n"
                      ".names pi2 pi3 po0\n"
                      "-1 1\n"
                      "1- 1\n"
                      ".names po0 po1\n"
                      "1 1\n"
                      ".end\n" );

  write_blif_params ps;
  ps.rename_ri_using_node = true;
  blif_read_after_write_test( klut, ps );
  ps.rename_ri_using_node = false;
  blif_read_after_write_test( klut, ps );
}

TEST_CASE( "write a k-LUT with name view into BLIF file", "[write_blif]" )
{
  names_view<klut_network> klut;

  const auto a = klut.create_pi( "a" );
  const auto b = klut.create_pi( "b" );

  const auto f1 = klut.create_or( a, b );
  klut.create_po( f1, "output1" );
  klut.create_po( f1, "output2" );

  klut.set_name( f1, "f1" );

  CHECK( klut.num_gates() == 1 );
  CHECK( klut.num_pis() == 2 );
  CHECK( klut.num_pos() == 2 );

  std::ostringstream out;
  write_blif( klut, out );

  /* additional spaces at the end of .inputs and .outputs */
  CHECK( out.str() == ".model top\n"
                      ".inputs a b \n"
                      ".outputs output1 output2 \n"
                      ".names new_n0\n"
                      "0\n"
                      ".names new_n1\n"
                      "1\n"
                      ".names a b f1\n"
                      "-1 1\n"
                      "1- 1\n"
                      ".names f1 output1\n"
                      "1 1\n"
                      ".names f1 output2\n"
                      "1 1\n"
                      ".end\n");

  write_blif_params ps;
  ps.rename_ri_using_node = true;
  blif_read_after_write_test( klut, ps );
  ps.rename_ri_using_node = false;
  blif_read_after_write_test( klut, ps );
}


TEST_CASE( "write a simple combinational k-LUT with multiple POs assigned by the same signal into BLIF file", "[write_blif]" )
{
  klut_network klut;

  const auto a = klut.create_pi();
  const auto b = klut.create_pi();

  const auto f1 = klut.create_or( a, b );
  klut.create_po( f1 );
  klut.create_po( f1 );

  CHECK( klut.num_gates() == 1 );
  CHECK( klut.num_pis() == 2 );
  CHECK( klut.num_pos() == 2 );

  write_blif_params ps;
  ps.rename_ri_using_node = true;
  blif_read_after_write_test( klut, ps );
  ps.rename_ri_using_node = false;
  blif_read_after_write_test( klut, ps );
}


TEST_CASE( "write a simple sequential k-LUT into BLIF file", "[write_blif]" )
{
  sequential<klut_network> klut;

  const auto a = klut.create_pi();
  const auto b = klut.create_pi();
  const auto c = klut.create_pi();

  const auto f1 = klut.create_or( a, b );
  const auto f2 = klut.create_ro(); // f2 <- f1
  const auto f3 = klut.create_or( f2, c );

  klut.create_po( f3 );
  klut.create_ri( f1 ); // f2 <- f1

  CHECK( klut.num_gates() == 2 );
  CHECK( klut.num_registers() == 1 );
  CHECK( klut.num_pis() == 3 );
  CHECK( klut.num_pos() == 1 );

  std::ostringstream out;
  write_blif( klut, out );

  /* additional spaces at the end of .inputs and .outputs */
  CHECK( out.str() == ".model top\n"
                      ".inputs pi2 pi3 pi4 \n"
                      ".outputs po0 \n"
                      ".latch li0 new_n6   3\n"
                      ".names new_n0\n"
                      "0\n"
                      ".names new_n1\n"
                      "1\n"
                      ".names new_n6 pi4 po0\n"
                      "-1 1\n"
                      "1- 1\n"
                      ".names pi2 pi3 new_n5\n"
                      "-1 1\n"
                      "1- 1\n"
                      ".names new_n5 li0\n"
                      "1 1\n"
                      ".end\n" );

  write_blif_params ps;
  ps.rename_ri_using_node = true;
  blif_read_after_write_test( klut, ps );
  ps.rename_ri_using_node = false;
  blif_read_after_write_test( klut, ps );
}

TEST_CASE( "write a sequential k-LUT with node being both RI and PO into BLIF file", "[write_blif]" )
{
  sequential<klut_network> klut;

  const auto a = klut.create_pi();
  const auto b = klut.create_pi();
  const auto c = klut.create_pi();

  const auto f1 = klut.create_or( a, b );
  const auto f2 = klut.create_ro(); // f2 <- f1
  const auto f3 = klut.create_or( f2, c );

  klut.create_po( f3 );
  klut.create_po( f1 );
  klut.create_ri( f1 ); // f2 <- f1

  CHECK( klut.num_gates() == 2 );
  CHECK( klut.num_registers() == 1 );
  CHECK( klut.num_pis() == 3 );
  CHECK( klut.num_pos() == 2 );

  std::ostringstream out;
  write_blif( klut, out );

  /* additional spaces at the end of .inputs and .outputs */
  CHECK( out.str() == ".model top\n"
                      ".inputs pi2 pi3 pi4 \n"
                      ".outputs po0 po1 \n"
                      ".latch li0 new_n6   3\n"
                      ".names new_n0\n"
                      "0\n"
                      ".names new_n1\n"
                      "1\n"
                      ".names new_n6 pi4 po0\n"
                      "-1 1\n"
                      "1- 1\n"
                      ".names pi2 pi3 po1\n"
                      "-1 1\n"
                      "1- 1\n"
                      ".names po1 li0\n"
                      "1 1\n"
                      ".end\n" );

  write_blif_params ps;
  ps.rename_ri_using_node = true;
  blif_read_after_write_test( klut, ps );
  ps.rename_ri_using_node = false;
  blif_read_after_write_test( klut, ps );
}

TEST_CASE( "write a sequential k-LUT with node being both RI and PO, and with name_view, into BLIF file", "[write_blif]" )
{
  names_view<sequential<klut_network>> klut;

  const auto a = klut.create_pi( "a" );
  const auto b = klut.create_pi( "b" );
  const auto c = klut.create_pi( "c" );

  const auto f1 = klut.create_or( a, b );
  const auto f2 = klut.create_ro(); // f2 <- f1
  const auto f3 = klut.create_or( f2, c );

  klut.set_name( f1, "f1" );
  klut.set_name( f2, "f2" );
  klut.set_name( f3, "f3" );

  klut.create_po( f3 );
  klut.create_po( f1 );
  klut.create_ri( f1 ); // f2 <- f1

  CHECK( klut.num_gates() == 2 );
  CHECK( klut.num_registers() == 1 );
  CHECK( klut.num_pis() == 3 );
  CHECK( klut.num_pos() == 2 );

  std::ostringstream out;
  write_blif( klut, out );

  /* additional spaces at the end of .inputs and .outputs */
  CHECK( out.str() == ".model top\n"
                      ".inputs a b c \n"
                      ".outputs po0 po1 \n"
                      ".latch li0 f2   3\n"
                      ".names new_n0\n"
                      "0\n"
                      ".names new_n1\n"
                      "1\n"
                      ".names f2 c f3\n"
                      "-1 1\n"
                      "1- 1\n"
                      ".names a b f1\n"
                      "-1 1\n"
                      "1- 1\n"
                      ".names f3 po0\n"
                      "1 1\n"
                      ".names f1 po1\n"
                      "1 1\n"
                      ".names f1 li0\n"
                      "1 1\n"
                      ".end\n");

  write_blif_params ps;
  ps.rename_ri_using_node = true;
  blif_read_after_write_test( klut, ps );
  ps.rename_ri_using_node = false;
  blif_read_after_write_test( klut, ps );
}

TEST_CASE( "write a sequential k-LUT with multiple fanout registers into BLIF file", "[write_blif]" )
{
  sequential<klut_network> klut;

  const auto a = klut.create_pi();
  const auto b = klut.create_pi();
  const auto c = klut.create_pi();

  const auto f1 = klut.create_maj( a, b, c );
  const auto f2 = klut.create_ro(); // f2 <- f1
  const auto f3 = klut.create_ro(); // f3 <- f1
  const auto f4 = klut.create_xor( f2, f3 );

  klut.create_po( f4 );
  klut.create_ri( f1 ); // f2 <- f1
  klut.create_ri( f1 ); // f3 <- f1

  CHECK( klut.num_gates() == 2 );
  CHECK( klut.num_registers() == 2 );
  CHECK( klut.num_pis() == 3 );
  CHECK( klut.num_pos() == 1 );

  std::ostringstream out;
  write_blif( klut, out );

  /* additional spaces at the end of .inputs and .outputs */
  CHECK( out.str() == ".model top\n"
                      ".inputs pi2 pi3 pi4 \n"
                      ".outputs po0 \n"
                      ".latch li0 new_n6   3\n"
                      ".latch li1 new_n7   3\n"
                      ".names new_n0\n"
                      "0\n"
                      ".names new_n1\n"
                      "1\n"
                      ".names new_n6 new_n7 po0\n"
                      "10 1\n"
                      "01 1\n"
                      ".names pi2 pi3 pi4 new_n5\n"
                      "-11 1\n"
                      "1-1 1\n"
                      "11- 1\n"
                      ".names new_n5 li0\n"
                      "1 1\n"
                      ".names new_n5 li1\n"
                      "1 1\n"
                      ".end\n" );

  write_blif_params ps;
  ps.rename_ri_using_node = true;
  blif_read_after_write_test( klut, ps );
  ps.rename_ri_using_node = false;
  blif_read_after_write_test( klut, ps );
}

TEST_CASE( "write a sequential k-LUT with name view", "[write_blif]" )
{
  names_view<sequential<klut_network>> klut;

  const auto a = klut.create_pi( "a" );
  const auto b = klut.create_pi( "b" );
  const auto c = klut.create_pi( "c" );

  const auto f1 = klut.create_maj( a, b, c );
  const auto f2 = klut.create_ro(); // f2 <- f1
  const auto f3 = klut.create_ro(); // f3 <- f1
  const auto f4 = klut.create_xor( f2, f3 );
  
  klut.set_name( f1, "f1" );
  klut.set_name( f2, "f2" );
  klut.set_name( f3, "f3" );
  klut.set_name( f4, "f4" );

  klut.create_po( f4, "output" );
  klut.create_ri( f1 ); // f2 <- f1
  klut.create_ri( f1 ); // f3 <- f1

  CHECK( klut.num_gates() == 2 );
  CHECK( klut.num_registers() == 2 );
  CHECK( klut.num_pis() == 3 );
  CHECK( klut.num_pos() == 1 );

  std::ostringstream out;
  write_blif( klut, out );

  /* additional spaces at the end of .inputs and .outputs */
  CHECK( out.str() == ".model top\n"
                      ".inputs a b c \n"
                      ".outputs output \n"
                      ".latch li0 f2   3\n"
                      ".latch li1 f3   3\n"
                      ".names new_n0\n"
                      "0\n"
                      ".names new_n1\n"
                      "1\n"
                      ".names f2 f3 f4\n"
                      "10 1\n"
                      "01 1\n"
                      ".names a b c f1\n"
                      "-11 1\n"
                      "1-1 1\n"
                      "11- 1\n"
                      ".names f4 output\n"
                      "1 1\n"
                      ".names f1 li0\n"
                      "1 1\n"
                      ".names f1 li1\n"
                      "1 1\n"
                      ".end\n" );

  write_blif_params ps;
  ps.rename_ri_using_node = true;
  blif_read_after_write_test( klut, ps );
  ps.rename_ri_using_node = false;
  blif_read_after_write_test( klut, ps );
}

TEST_CASE( "write a sequential k-LUT with name view and rename ris", "[write_blif]" )
{
  names_view<sequential<klut_network>> klut;

  const auto a = klut.create_pi( "a" );
  const auto b = klut.create_pi( "b" );
  const auto c = klut.create_pi( "c" );

  const auto f1 = klut.create_maj( a, b, c );
  const auto f2 = klut.create_ro(); // f2 <- f1
  const auto f3 = klut.create_ro(); // f3 <- f1
  const auto f4 = klut.create_xor( f2, f3 );
  
  klut.set_name( f1, "maj(a,b,c)" );
  klut.set_name( f2, "dff1" );
  klut.set_name( f3, "dff2" );
  klut.set_name( f4, "xor(dff1,dff2)" );

  klut.create_po( f4, "output" );
  klut.create_ri( f1 ); // f2 <- f1
  klut.create_ri( f1 ); // f3 <- f1

  CHECK( klut.num_gates() == 2 );
  CHECK( klut.num_registers() == 2 );
  CHECK( klut.num_pis() == 3 );
  CHECK( klut.num_pos() == 1 );

  std::ostringstream out;
  write_blif_params ps;
  ps.rename_ri_using_node = true;
  write_blif( klut, out, ps );

  /* additional spaces at the end of .inputs and .outputs */
  CHECK( out.str() == ".model top\n"
                      ".inputs a b c \n"
                      ".outputs output \n"
                      ".latch maj(a,b,c) dff1   3\n"
                      ".latch maj(a,b,c) dff2   3\n"
                      ".names new_n0\n"
                      "0\n"
                      ".names new_n1\n"
                      "1\n"
                      ".names dff1 dff2 xor(dff1,dff2)\n"
                      "10 1\n"
                      "01 1\n"
                      ".names a b c maj(a,b,c)\n"
                      "-11 1\n"
                      "1-1 1\n"
                      "11- 1\n"
                      ".names xor(dff1,dff2) output\n"
                      "1 1\n"
                      ".end\n" );

  ps.rename_ri_using_node = true;
  blif_read_after_write_test( klut, ps );
  ps.rename_ri_using_node = false;
  blif_read_after_write_test( klut, ps );
}
TEST_CASE( "write a k-LUT with non-contiguous CI node ids into BLIF file", "[write_blif]" )
{
  /* Creating a primary input after a gate leaves gaps in the CI node ids, which is also
     what `lut_map` produces on larger networks. The names the writer declares in `.inputs`
     must be the same ones it references in the `.names` bodies. */
  klut_network klut;

  auto const a = klut.create_pi();
  auto const b = klut.create_pi();
  auto const f = klut.create_and( a, b );
  auto const c = klut.create_pi();
  auto const g = klut.create_and( f, c );
  klut.create_po( g );

  std::vector<klut_network::node> cis;
  klut.foreach_ci( [&]( auto const& n ) { cis.push_back( n ); } );
  REQUIRE( cis.size() == 3u );
  CHECK( cis[2] != cis[1] + 1 ); /* the gap this test is about */

  std::ostringstream out;
  write_blif( klut, out );

  CHECK( out.str() == ".model top\n"
                      ".inputs pi2 pi3 pi5 \n"
                      ".outputs po0 \n"
                      ".names new_n0\n"
                      "0\n"
                      ".names new_n1\n"
                      "1\n"
                      ".names pi2 pi3 new_n4\n"
                      "11 1\n"
                      ".names new_n4 pi5 po0\n"
                      "11 1\n"
                      ".end\n" );

  blif_read_after_write_test( klut );
}

TEST_CASE( "names in a BLIF file never connect different signals", "[write_blif]" )
{
  /* every name here is one that the writer would otherwise generate or that belongs to another signal */
  names_view<klut_network> klut;
  auto const a = klut.create_pi( "new_n5" );
  auto const b = klut.create_pi();
  auto const c = klut.create_pi( "pi3" );
  auto const f = klut.create_and( a, b );
  auto const g = klut.create_or( f, c );
  auto const h = klut.create_xor( f, g );
  klut.set_name( f, "pi3" );
  klut.set_name( g, "not a name" );
  klut.create_po( h );
  klut.create_po( g, "po0" );
  klut.create_po( f, "new_n6" );

  std::ostringstream out;
  write_blif( klut, out );

  names_view<klut_network> read;
  std::istringstream in( out.str() );
  REQUIRE( lorina::read_blif( in, blif_reader( read ) ) == lorina::return_code::success );

  CHECK( read.num_gates() == klut.num_gates() );
  CHECK( read.get_name( read.pi_at( 0 ) ) == "new_n5" );
  CHECK( read.get_name( read.pi_at( 2 ) ) == "pi3" );
  CHECK( read.get_output_name( 1 ) == "po0" );
  CHECK( read.get_output_name( 2 ) == "new_n6" );
  default_simulator<kitty::dynamic_truth_table> const sim( 3u );
  CHECK( simulate<kitty::dynamic_truth_table>( read, sim ) == simulate<kitty::dynamic_truth_table>( klut, sim ) );
}

TEST_CASE( "write complemented outputs and register inputs into BLIF file", "[write_blif]" )
{
  names_view<sequential<aig_network>> aig;
  auto const a = aig.create_pi( "a" );
  auto const b = aig.create_pi( "b" );
  auto const f = aig.create_and( a, b );
  auto const q = aig.create_ro();
  aig.set_name( f, "f" );
  aig.create_po( !f, "f_n" );
  aig.create_po( q, "q" );
  aig.create_ri( !f );

  write_blif_params ps;
  ps.rename_ri_using_node = true;
  std::ostringstream out;
  write_blif( aig, out, ps );

  /* the register input cannot take the name of a gate that it inverts */
  CHECK( out.str() == ".model top\n"
                      ".inputs a b \n"
                      ".outputs f_n q \n"
                      ".latch li0 new_n4   3\n"
                      ".names new_n0\n"
                      "0\n"
                      ".names a b f\n"
                      "11 1\n"
                      ".names f f_n\n"
                      "0 1\n"
                      ".names new_n4 q\n"
                      "1 1\n"
                      ".names f li0\n"
                      "0 1\n"
                      ".end\n" );
}

TEST_CASE( "reject interface names that BLIF cannot represent", "[write_blif]" )
{
  auto const check_rejected = []( auto const& ntk ) {
    std::ostringstream out;
    CHECK_THROWS_AS( write_blif( ntk, out ), std::invalid_argument );
    CHECK( out.str().empty() );
  };

  for ( std::string const name : { "a b", "a#b", "a\\b", "a\nb", "new_n0" } )
  {
    names_view<klut_network> klut;
    auto const a = klut.create_pi( name );
    klut.create_po( a );
    check_rejected( klut );
  }

  names_view<klut_network> inputs;
  inputs.create_po( inputs.create_and( inputs.create_pi( "a" ), inputs.create_pi( "a" ) ) );
  check_rejected( inputs );

  names_view<aig_network> outputs;
  auto const a = outputs.create_pi( "a" );
  outputs.create_po( a, "f" );
  outputs.create_po( !a, "f" );
  check_rejected( outputs );

  /* an existing file is left alone */
  std::string const filename = "write_blif_rejected.blif";
  std::ofstream( filename ) << "content";
  CHECK_THROWS_AS( write_blif( outputs, filename ), std::invalid_argument );
  std::string content;
  std::ifstream( filename ) >> content;
  CHECK( content == "content" );
  std::remove( filename.c_str() );
}
