#include <catch.hpp>

#include <clocale>
#include <sstream>
#include <string>

#include <mockturtle/algorithms/cleanup.hpp>
#include <mockturtle/algorithms/node_resynthesis.hpp>
#include <mockturtle/algorithms/node_resynthesis/mig_npn.hpp>
#include <mockturtle/algorithms/simulation.hpp>
#include <mockturtle/io/blif_reader.hpp>
#include <mockturtle/io/write_blif.hpp>
#include <mockturtle/networks/cover.hpp>
#include <mockturtle/networks/klut.hpp>
#include <mockturtle/networks/mig.hpp>
#include <mockturtle/networks/sequential.hpp>
#include <mockturtle/views/names_view.hpp>

#include <kitty/kitty.hpp>
#include <lorina/blif.hpp>

using namespace mockturtle;

TEST_CASE( "Read BLIF with empty port lists", "[blif_reader]" )
{
  klut_network klut;
  std::istringstream in( ".model empty\n.inputs\n.outputs\n.end\n" );
  REQUIRE( lorina::read_blif( in, blif_reader( klut ) ) == lorina::return_code::success );
  CHECK( klut.num_pis() == 0u );
  CHECK( klut.num_pos() == 0u );
}

TEST_CASE( "Read only the first flat BLIF model", "[blif_reader]" )
{
  const auto* boundary = GENERATE( ".end\n.model ", ".model\f", ".model\v" );
  klut_network klut;
  std::istringstream in( std::string( ".model first\n.inputs a \\\n# end of inputs\n.outputs a\n" ) +
                         boundary + "second\n.inputs b\n.outputs b\n.end\n" );
  REQUIRE( lorina::read_blif_model( in, blif_reader( klut ) ) == lorina::return_code::success );
  CHECK( klut.num_pis() == 1u );
  CHECK( klut.num_pos() == 1u );
}

TEST_CASE( "Reject a BLIF model with duplicate drivers or undriven sinks", "[blif_reader]" )
{
  const auto* body = GENERATE( ".inputs a\n.outputs a\n.names a\n1\n", ".outputs missing\n",
                               ".latch missing state\n.outputs state\n" );
  CAPTURE( body );
  sequential<klut_network> klut;
  std::istringstream in( std::string( ".model top\n" ) + body + ".end\n" );
  CHECK( lorina::read_blif_model( in, blif_reader( klut ) ) == lorina::return_code::parse_error );
}

TEST_CASE( "Reject a BLIF latch in a combinational network", "[blif_reader]" )
{
  klut_network klut;
  std::istringstream in( ".model top\n.inputs a\n.outputs state\n.latch a state\n.end\n" );
  CHECK_THROWS_AS( lorina::read_blif_model( in, blif_reader( klut ) ), std::invalid_argument );
}

TEST_CASE( "Read BLIF inputs declared after the gates that use them", "[blif_reader]" )
{
  klut_network klut;
  std::istringstream in( ".model top\n.inputs b\n.outputs y\n.names a b y\n10 1\n.inputs a\n.end\n" );
  REQUIRE( lorina::read_blif_model( in, blif_reader( klut ) ) == lorina::return_code::success );
  CHECK( klut.num_pis() == 2u );
  CHECK( klut.num_gates() == 1u );
}

TEST_CASE( "Keep UTF-8 bytes of BLIF names in single-byte locales", "[blif_reader]" )
{
  /* 0xA0, the last byte of "à", is a space in these locales. */
  const std::string previous = std::setlocale( LC_CTYPE, nullptr );
  static_cast<void>( std::setlocale( LC_CTYPE, "French_France.1252" ) || std::setlocale( LC_CTYPE, "fr_FR.ISO-8859-1" ) );
  names_view<klut_network> klut;
  std::istringstream in( ".model top\n.inputs \xc3\xa0\n.outputs \xc3\xa0\n.end\n" );
  const auto result = lorina::read_blif_model( in, blif_reader( klut ) );
  std::setlocale( LC_CTYPE, previous.c_str() );
  REQUIRE( result == lorina::return_code::success );
  CHECK( klut.get_name( klut.make_signal( klut.pi_at( 0 ) ) ) == "\xc3\xa0" );
  CHECK( klut.get_output_name( 0 ) == "\xc3\xa0" );
}

TEST_CASE( "BLIF reports undriven outputs in the whole-stream reader", "[blif_reader]" )
{
  klut_network klut;
  std::istringstream in( ".model top\n.outputs missing\n.end\n" );
  CHECK( lorina::read_blif( in, blif_reader( klut ) ) == lorina::return_code::parse_error );
}

TEST_CASE( "read a combinational BLIF file into KLUT network", "[blif_reader]" )
{
  klut_network klut;

  std::string file{
      ".model top\n"
      ".inputs a b c\n"
      ".outputs y1 y2\n"
      ".names a b n1\n"
      "11 1\n"
      ".names c n1 n2\n"
      "1- 1\n"
      "-1 1\n"
      ".names n2 y1\n"
      "0 1\n"
      ".names n2 y2\n"
      "1 1\n"
      ".end\n" };

  std::istringstream in( file );
  auto result = lorina::read_blif( in, blif_reader( klut ) );

  /* structural checks */
  CHECK( result == lorina::return_code::success );
  CHECK( klut.size() == 9 );
  CHECK( klut.num_pis() == 3 );
  CHECK( klut.num_pos() == 2 );
  CHECK( klut.num_gates() == 4 );

  /* functional checks */
  default_simulator<kitty::dynamic_truth_table> sim( klut.num_pis() );
  const auto tts = simulate<kitty::dynamic_truth_table>( klut, sim );
  klut.foreach_po( [&]( auto const&, auto i ) {
    switch ( i )
    {
    case 0:
      CHECK( kitty::to_hex( tts[i] ) == "07" );
      break;
    case 1:
      CHECK( kitty::to_hex( tts[i] ) == "f8" );
      break;
    }
  } );
}

TEST_CASE( "read BLIF whitespace, comments, and continued declarations", "[blif_reader]" )
{
  klut_network klut;
  std::istringstream in( ".model top\n"
                         ".inputs a\\\n"
                         "# input list continues\n"
                         "b\tc # another input\n"
                         ".outputs y zero\n"
                         ".names a b y\n"
                         "11 1 # AND\n"
                         ".names c zero\n"
                         ".end" );
  REQUIRE( lorina::read_blif( in, blif_reader( klut ) ) == lorina::return_code::success );
  CHECK( klut.num_pis() == 3u );
  REQUIRE( klut.num_pos() == 2u );
  const auto tables = simulate<kitty::dynamic_truth_table>( klut, default_simulator<kitty::dynamic_truth_table>( 3u ) );
  CHECK( kitty::to_hex( tables[0] ) == "88" );
  CHECK( kitty::to_hex( tables[1] ) == "00" );
}

TEST_CASE( "reject BLIF cover rows with extra tokens or mixed polarity", "[blif_reader]" )
{
  const auto* const rows = GENERATE( "1 1 trailing\r\n", "0 1\r\n1 0\r\n" );
  std::istringstream in( std::string( ".model top\r\n.inputs a\r\n.outputs y\r\n.names a y\r\n" ) + rows + ".end\r\n" );
  CHECK( lorina::read_blif( in, lorina::blif_reader{} ) == lorina::return_code::parse_error );
}

TEST_CASE( "read a sequential BLIF file with 5 parameter latches that is not in topological order", "[blif_reader]" )
{
  sequential<klut_network> klut;

  std::string file{
      ".model top\n"
      ".inputs clock a b c d\n"
      ".outputs f\n"
      ".names li1 a li0\n"
      "01 1\n"
      ".names lo0 new_new_n19__ li1\n"
      "01 1\n"
      ".names a lo1 new_new_n15__\n"
      "01 1\n"
      ".names d new_new_n15__ new_new_n16__\n"
      "00 1\n"
      ".names b lo2 new_new_n17__\n"
      "00 1\n"
      ".names new_new_n15__ new_new_n17__ new_new_n18__\n"
      "00 1\n"
      ".names new_new_n16__ new_new_n18__ new_new_n19__\n"
      "00 1\n"
      ".names new_new_n19__ new_new_n17__ li3\n"
      "00 1\n"
      ".names lo3 lo4 new_new_n20__\n"
      "00 1\n"
      ".names new_new_n20__ new_new_n18__ li4\n"
      "00 1\n"
      ".names c new_new_n17__ li2\n"
      "00 1\n"
      ".names li1 li4 f\n"
      "00 1\n"
      ".latch li0 lo0 fe clock 0\n"
      ".latch li1 lo1 re clock 1\n"
      ".latch li2 lo2 ah clock 2\n"
      ".latch li3 lo3 al clock 3\n"
      ".latch li4 lo4 as clock 1\n"
      ".end\n" };

  std::istringstream in( file );
  const auto result = lorina::read_blif( in, blif_reader( klut ) );

  /* structural checks */
  CHECK( result == lorina::return_code::success );
  CHECK( klut.num_pis() == 5 );
  CHECK( klut.num_pos() == 1 );
  CHECK( klut.num_registers() == 5 );
  CHECK( klut.num_gates() == 12 );

  klut.foreach_ro( [&]( auto ro, auto i ) {
    (void)ro;
    auto l_info = klut.register_at( i );
    switch ( i )
    {
    case 0:
      CHECK( l_info.type == "fe" );
      CHECK( l_info.control == "clock" );
      CHECK( l_info.init == 0 );
      break;
    case 1:
      CHECK( l_info.type == "re" );
      CHECK( l_info.control == "clock" );
      CHECK( l_info.init == 1 );
      break;
    case 2:
      CHECK( l_info.type == "ah" );
      CHECK( l_info.control == "clock" );
      CHECK( l_info.init == 2 );
      break;
    case 3:
      CHECK( l_info.type == "al" );
      CHECK( l_info.control == "clock" );
      CHECK( l_info.init == 3 );
      break;
    case 4:
      CHECK( l_info.type == "as" );
      CHECK( l_info.control == "clock" );
      CHECK( l_info.init == 1 );
      break;
    }
  } );

  mig_npn_resynthesis resyn;
  sequential<mig_network> mig;
  node_resynthesis( mig, klut, resyn );
  CHECK( mig.num_pis() == 5 );
  CHECK( mig.num_pos() == 1 );
  CHECK( mig.num_registers() == 5 );
  CHECK( mig.num_gates() == 12 );

  mig.foreach_ro( [&]( auto ro, auto i ) {
    (void)ro;
    auto l_info = mig.register_at( i );
    switch ( i )
    {
    case 0:
      CHECK( l_info.type == "fe" );
      CHECK( l_info.control == "clock" );
      CHECK( l_info.init == 0 );
      break;
    case 1:
      CHECK( l_info.type == "re" );
      CHECK( l_info.control == "clock" );
      CHECK( l_info.init == 1 );
      break;
    case 2:
      CHECK( l_info.type == "ah" );
      CHECK( l_info.control == "clock" );
      CHECK( l_info.init == 2 );
      break;
    case 3:
      CHECK( l_info.type == "al" );
      CHECK( l_info.control == "clock" );
      CHECK( l_info.init == 3 );
      break;
    case 4:
      CHECK( l_info.type == "as" );
      CHECK( l_info.control == "clock" );
      CHECK( l_info.init == 1 );
      break;
    }
  } );
}

TEST_CASE( "read a BLIF file containing latch declaration bug that requires updated 'split' function", "[blif_reader]" )
{
  sequential<klut_network> klut;

  std::string file{
      ".model top\n"
      ".inputs clock a b c d\n"
      ".outputs f\n"
      ".latch     lo0_in        lo0  1\n"
      ".latch     lo1_in        lo1  1\n"
      ".latch     lo2_in        lo2  1\n"
      ".names a lo1 new_n16_\n"
      "01 1\n"
      ".names d new_n16_ new_n17_\n"
      "00 1\n"
      ".names b lo2 new_n18_\n"
      "00 1\n"
      ".names new_n16_ new_n18_ new_n19_\n"
      "00 1\n"
      ".names new_n17_ new_n19_ new_n20_\n"
      "00 1\n"
      ".names lo0 new_n20_ lo1_in\n"
      "01 1\n"
      ".names a lo1_in lo0_in\n"
      "10 1\n"
      ".names c new_n18_ lo2_in\n"
      "00 1\n"
      ".names lo1_in f\n"
      "0 1\n"
      ".end\n" };

  std::istringstream in( file );
  const auto result = lorina::read_blif( in, blif_reader( klut ) );

  /* structural checks */
  CHECK( result == lorina::return_code::success );
  CHECK( klut.num_pis() == 5 );
  CHECK( klut.num_pos() == 1 );
  CHECK( klut.num_registers() == 3 );
  CHECK( klut.num_gates() == 9 );
}

TEST_CASE( "read a combinational BLIF file with max terms", "[blif_reader]" )
{
  klut_network klut, klut2;

  std::string file{
      ".model top\n"
      ".inputs a b c\n"
      ".outputs f g\n"
      ".names a b c f\n"
      "11- 1\n"
      "0-1 1\n"
      ".names a b c g\n"
      "0-0 0\n"
      "10- 0\n"
      ".end\n" };

  std::istringstream in( file );
  auto result = lorina::read_blif( in, blif_reader( klut ) );
  CHECK( result == lorina::return_code::success );

  /* structural checks */
  CHECK( klut.size() == 6 );
  CHECK( klut.num_pis() == 3 );
  CHECK( klut.num_pos() == 2 );
  CHECK( klut.num_gates() == 1 );

  std::stringstream out;
  write_blif( klut, out );
  result = lorina::read_blif( out, blif_reader( klut2 ) );
  CHECK( result == lorina::return_code::success );

  /* structural checks */
  CHECK( klut2.size() == 7 );
  CHECK( klut2.num_pis() == 3 );
  CHECK( klut2.num_pos() == 2 );
  CHECK( klut2.num_gates() == 2 );

  /* functional checks */
  default_simulator<kitty::dynamic_truth_table> sim( klut.num_pis() );
  const auto tts = simulate<kitty::dynamic_truth_table>( klut, sim );
  CHECK( kitty::to_hex( tts[0] ) == "d8" );
  CHECK( kitty::to_hex( tts[1] ) == "d8" );
  CHECK( tts == simulate<kitty::dynamic_truth_table>( klut2, sim ) );
}

TEST_CASE( "read a combinational BLIF file into cover network", "[blif_reader]" )
{
  cover_network cover;

  std::string file{
      ".model top\n"
      ".inputs a b c\n"
      ".outputs y1 y2\n"
      ".names a b n1\n"
      "11 1\n"
      ".names c n1 n2\n"
      "1- 1\n"
      "-1 1\n"
      ".names n2 y1\n"
      "0 1\n"
      ".names n2 y2\n"
      "1 1\n"
      ".end\n" };

  std::istringstream in( file );
  auto result = lorina::read_blif( in, blif_reader( cover ) );

  /* structural checks */
  CHECK( result == lorina::return_code::success );
  CHECK( cover.size() == 9 );
  CHECK( cover.num_pis() == 3 );
  CHECK( cover.num_pos() == 2 );
  CHECK( cover.num_gates() == 4 );
}

TEST_CASE( "cover network, read a BLIF file containing latch declaration bug that requires updated 'split' function", "[blif_reader]" )
{
  sequential<cover_network> cover;

  std::string file{
      ".model top\n"
      ".inputs clock a b c d\n"
      ".outputs f\n"
      ".latch     lo0_in        lo0  1\n"
      ".latch     lo1_in        lo1  1\n"
      ".latch     lo2_in        lo2  1\n"
      ".names a lo1 new_n16_\n"
      "01 1\n"
      ".names d new_n16_ new_n17_\n"
      "00 1\n"
      ".names b lo2 new_n18_\n"
      "00 1\n"
      ".names new_n16_ new_n18_ new_n19_\n"
      "00 1\n"
      ".names new_n17_ new_n19_ new_n20_\n"
      "00 1\n"
      ".names lo0 new_n20_ lo1_in\n"
      "01 1\n"
      ".names a lo1_in lo0_in\n"
      "10 1\n"
      ".names c new_n18_ lo2_in\n"
      "00 1\n"
      ".names lo1_in f\n"
      "0 1\n"
      ".end\n" };

  std::istringstream in( file );
  const auto result = lorina::read_blif( in, blif_reader( cover ) );

  /* structural checks */
  CHECK( result == lorina::return_code::success );
  CHECK( cover.num_pis() == 5 );
  CHECK( cover.num_pos() == 1 );
  CHECK( cover.num_registers() == 3 );
  CHECK( cover.num_gates() == 9 );
}
