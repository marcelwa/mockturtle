#include <catch.hpp>

#include <kitty/static_truth_table.hpp>
#include <mockturtle/algorithms/simulation.hpp>
#include <mockturtle/io/aiger_reader.hpp>
#include <mockturtle/io/write_aiger.hpp>
#include <mockturtle/networks/aig.hpp>
#include <mockturtle/networks/mig.hpp>
#include <mockturtle/networks/sequential.hpp>
#include <mockturtle/views/cut_view.hpp>
#include <mockturtle/views/names_view.hpp>
#include <mockturtle/views/topo_view.hpp>

#include <lorina/aiger.hpp>

#include <cstdio>
#include <fstream>
#include <iterator>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

template<
    typename T,
    typename Traits = std::char_traits<T>,
    typename Container = std::vector<T>>
struct seq_buffer : std::basic_streambuf<T, Traits>
{
  using base_type = std::basic_streambuf<T, Traits>;
  using int_type = typename base_type::int_type;
  using traits_type = typename base_type::traits_type;

  virtual int_type overflow( int_type ch )
  {
    if ( traits_type::eq_int_type( ch, traits_type::eof() ) )
    {
      return traits_type::eof();
    }
    c.push_back( traits_type::to_char_type( ch ) );
    return ch;
  }

  Container const& data() const
  {
    return c;
  }

private:
  Container c;
};

using namespace mockturtle;

TEST_CASE( "write single-gate AIG into AIGER file", "[write_aiger]" )
{
  aig_network aig;

  const auto a = aig.create_pi();
  const auto b = aig.create_pi();

  const auto f1 = aig.create_or( a, b );
  aig.create_po( f1 );

  seq_buffer<char> buffer;
  std::ostream os( &buffer );
  write_aiger( aig, os );

  CHECK( buffer.data() ==
         std::vector<char>{
             0x61, 0x69, 0x67, 0x20, // aig
             0x33, 0x20,             // M=3 (I+L+A)
             0x32, 0x20,             // I=2
             0x30, 0x20,             // L=0
             0x31, 0x20,             // O=1
             0x31, 0x0a,             // A=1
             0x37, 0x0a,             // 1 PO
             0x01, 0x02,             // 1 AND gate
             0x63                    // comment
         } );
}

TEST_CASE( "write binary AIGER into a file", "[write_aiger]" )
{
  aig_network aig;

  std::vector<aig_network::signal> pis;
  for ( auto i = 0u; i < 6u; ++i )
  {
    pis.push_back( aig.create_pi() );
  }

  aig.create_po( aig.create_and( pis[0], pis[1] ) );

  std::string const filename = "write_aiger_binary.aig";
  write_aiger( aig, filename );

  std::ifstream in( filename, std::ifstream::in | std::ifstream::binary );
  REQUIRE( in.is_open() );
  std::vector<char> const data{ std::istreambuf_iterator<char>{ in }, std::istreambuf_iterator<char>{} };
  in.close();
  CHECK( std::remove( filename.c_str() ) == 0 );

  CHECK( data ==
         std::vector<char>{
             0x61, 0x69, 0x67, 0x20, // aig
             0x37, 0x20,             // M=7 (I+L+A)
             0x36, 0x20,             // I=6
             0x30, 0x20,             // L=0
             0x31, 0x20,             // O=1
             0x31, 0x0a,             // A=1
             0x31, 0x34, 0x0a,       // 1 PO
             0x0a, 0x02,             // 1 AND gate
             0x63                    // comment
         } );
}

TEST_CASE( "write AIG for XOR into AIGERfile", "[write_aiger]" )
{
  aig_network aig;

  const auto a = aig.create_pi();
  const auto b = aig.create_pi();

  const auto f1 = aig.create_nand( a, b );
  const auto f2 = aig.create_nand( a, f1 );
  const auto f3 = aig.create_nand( b, f1 );
  const auto f4 = aig.create_nand( f2, f3 );
  aig.create_po( f4 );

  seq_buffer<char> buffer;
  std::ostream os( &buffer );
  write_aiger( aig, os );

  CHECK( buffer.data() ==
         std::vector<char>{
             0x61, 0x69, 0x67, 0x20, // aig
             0x36, 0x20,             // M=6 (I+L+A)
             0x32, 0x20,             // I=2
             0x30, 0x20,             // L=0
             0x31, 0x20,             // O=1
             0x34, 0x0a,             // A=4
             0x31, 0x33, 0x0a,       // 1 PO
             0x02, 0x02,             // 4 AND gates
             0x01, 0x05,
             0x03, 0x03,
             0x01, 0x02,
             0x63 // comment
         } );
}

TEST_CASE( "write sequential AIG into AIGER file", "[write_aiger]" )
{
  sequential<aig_network> aig;

  const auto a = aig.create_pi();  /* var 1 */
  const auto ro = aig.create_ro(); /* var 2 */

  const auto f1 = aig.create_and( a, ro ); /* var 3 */
  aig.create_po( f1 );
  aig.create_ri( f1 );

  seq_buffer<char> buffer;
  std::ostream os( &buffer );
  write_aiger( aig, os );

  CHECK( buffer.data() ==
         std::vector<char>{
             0x61, 0x69, 0x67, 0x20, // aig
             0x33, 0x20,             // M=3 (I+L+A)
             0x31, 0x20,             // I=1
             0x31, 0x20,             // L=1
             0x31, 0x20,             // O=1
             0x31, 0x0a,             // A=1
             0x36, 0x20, 0x34, 0x0a, // 1 latch, reset == own literal (undefined)
             0x36, 0x0a,             // 1 PO
             0x02, 0x02,             // 1 AND gate
             0x63                    // comment
         } );
}

TEST_CASE( "write sequential AIG with register initialization values", "[write_aiger]" )
{
  for ( uint8_t const init : { uint8_t( 0 ), uint8_t( 1 ) } )
  {
    sequential<aig_network> aig;

    const auto a = aig.create_pi();
    const auto ro = aig.create_ro();

    const auto f1 = aig.create_and( a, ro );
    aig.create_po( f1 );
    aig.create_ri( f1 );

    mockturtle::register_t reg;
    reg.init = init;
    aig.set_register( 0, reg );

    seq_buffer<char> buffer;
    std::ostream os( &buffer );
    write_aiger( aig, os );

    /* the latch line carries an explicit reset value: "6 <init>\n" */
    std::vector<char> expected{
        0x61, 0x69, 0x67, 0x20, // aig
        0x33, 0x20,             // M=3
        0x31, 0x20,             // I=1
        0x31, 0x20,             // L=1
        0x31, 0x20,             // O=1
        0x31, 0x0a,             // A=1
        0x36, 0x20              // latch next state, followed by reset value
    };
    expected.push_back( static_cast<char>( '0' + init ) );
    expected.insert( expected.end(), { 0x0a, 0x36, 0x0a, 0x02, 0x02, 0x63 } );

    CHECK( buffer.data() == expected );
  }
}

TEST_CASE( "write and read back a sequential AIG in AIGER format", "[write_aiger]" )
{
  sequential<aig_network> aig;

  const auto a = aig.create_pi();
  const auto b = aig.create_pi();
  const auto ro0 = aig.create_ro();
  const auto ro1 = aig.create_ro();

  const auto f1 = aig.create_and( a, ro0 );
  const auto f2 = aig.create_and( b, ro1 );
  const auto f3 = aig.create_and( f1, f2 );

  aig.create_po( f3 );
  aig.create_ri( f1 );
  aig.create_ri( f2 );

  mockturtle::register_t reg0;
  reg0.init = 0u;
  aig.set_register( 0, reg0 );
  mockturtle::register_t reg1;
  reg1.init = 1u;
  aig.set_register( 1, reg1 );

  std::ostringstream out;
  write_aiger( aig, out );

  sequential<aig_network> read_aig;
  std::istringstream in( out.str() );
  CHECK( lorina::read_aiger( in, aiger_reader( read_aig ) ) == lorina::return_code::success );

  CHECK( read_aig.num_pis() == aig.num_pis() );
  CHECK( read_aig.num_pos() == aig.num_pos() );
  CHECK( read_aig.num_registers() == aig.num_registers() );
  CHECK( read_aig.num_gates() == aig.num_gates() );
  CHECK( read_aig.register_at( 0 ).init == 0u );
  CHECK( read_aig.register_at( 1 ).init == 1u );
}

TEST_CASE( "write latch names into the AIGER symbol table", "[write_aiger]" )
{
  names_view<sequential<aig_network>> aig;

  const auto a = aig.create_pi();
  const auto ro = aig.create_ro();

  const auto f1 = aig.create_and( a, ro );
  aig.create_po( f1 );
  aig.create_ri( f1 );

  aig.set_name( a, "x0" );
  aig.set_name( ro, "state" );
  aig.set_output_name( 0, "y0" );

  std::ostringstream out;
  write_aiger( aig, out );

  const auto written = out.str();
  CHECK( written.find( "i0 x0\n" ) != std::string::npos );
  CHECK( written.find( "l0 state\n" ) != std::string::npos );
  CHECK( written.find( "o0 y0\n" ) != std::string::npos );

  /* the names must survive a round trip through the reader */
  names_view<sequential<aig_network>> read_aig;
  std::istringstream in( written );
  CHECK( lorina::read_aiger( in, aiger_reader( read_aig ) ) == lorina::return_code::success );

  CHECK( read_aig.get_name( read_aig.make_signal( read_aig.pi_at( 0 ) ) ) == "x0" );
  CHECK( read_aig.get_name( read_aig.make_signal( read_aig.ro_at( 0 ) ) ) == "state" );
  CHECK( read_aig.get_output_name( 0 ) == "y0" );
}

TEST_CASE( "write sequential AIG with an undefined register reset", "[write_aiger]" )
{
  sequential<aig_network> aig;

  const auto a = aig.create_pi();
  const auto ro = aig.create_ro();

  const auto f1 = aig.create_and( a, ro );
  aig.create_po( f1 );
  aig.create_ri( f1 );

  /* the register keeps its default (undefined) reset value */
  CHECK( aig.register_at( 0 ).init != 0u );
  CHECK( aig.register_at( 0 ).init != 1u );

  std::ostringstream out;
  write_aiger( aig, out );

  /* an undefined reset is encoded by repeating the latch's own literal, not by
     omitting the field -- an omitted field means 0 in the AIGER format */
  CHECK( out.str().find( "6 4\n" ) != std::string::npos );

  sequential<aig_network> read_aig;
  std::istringstream in( out.str() );
  CHECK( lorina::read_aiger( in, aiger_reader( read_aig ) ) == lorina::return_code::success );

  CHECK( read_aig.num_registers() == 1u );
  CHECK( read_aig.register_at( 0 ).init != 0u );
  CHECK( read_aig.register_at( 0 ).init != 1u );
}

namespace
{

/* writes a network, reads it back, and returns the copy */
template<typename Ntk>
Ntk write_and_read( Ntk const& ntk )
{
  std::ostringstream out;
  write_aiger( ntk, out );

  Ntk result;
  std::istringstream in( out.str() );
  CHECK( lorina::read_aiger( in, aiger_reader( result ) ) == lorina::return_code::success );
  return result;
}

} // namespace

TEST_CASE( "write AIG with an input created after a gate", "[write_aiger]" )
{
  aig_network aig;
  const auto a = aig.create_pi();
  const auto b = aig.create_pi();
  const auto f1 = aig.create_and( a, b );
  const auto c = aig.create_pi();
  aig.create_po( aig.create_and( f1, !c ) );

  const auto result = write_and_read( aig );

  CHECK( result.num_pis() == 3u );
  CHECK( result.num_gates() == 2u );
  CHECK( simulate<kitty::static_truth_table<3u>>( result ) == simulate<kitty::static_truth_table<3u>>( aig ) );
}

TEST_CASE( "write AIG with dead nodes and gates that precede their fanins", "[write_aiger]" )
{
  aig_network aig;
  const auto a = aig.create_pi();
  const auto b = aig.create_pi();
  const auto c = aig.create_pi();
  const auto f1 = aig.create_and( a, b );
  const auto f2 = aig.create_and( f1, c );
  aig.create_po( f2 );
  aig.substitute_node( aig.get_node( f1 ), aig.create_and( a, !b ) );
  CHECK( aig.is_dead( aig.get_node( f1 ) ) );

  /* an output may still refer to a dead node */
  aig.create_po( f1 );

  const auto result = write_and_read( aig );

  CHECK( result.num_gates() == 3u );
  const auto tts = simulate<kitty::static_truth_table<3u>>( result );
  CHECK( tts[0]._bits == 0x20 );
  CHECK( tts[1]._bits == 0x88 );
}

TEST_CASE( "write AIG with a dangling gate in unchanged order", "[write_aiger]" )
{
  aig_network aig;
  const auto a = aig.create_pi();
  const auto b = aig.create_pi();
  aig.create_and( a, b );
  aig.create_po( aig.create_and( a, !b ) );

  std::ostringstream out;
  write_aiger( aig, out );

  CHECK( out.str() == "aig 4 2 0 1 2\n8\n\x02\x02\x03\x03"
                      "c" );
}

TEST_CASE( "write sequential AIG with inputs and registers created after a gate", "[write_aiger]" )
{
  names_view<sequential<aig_network>> aig;
  const auto a = aig.create_pi();
  const auto b = aig.create_pi();
  const auto f1 = aig.create_and( a, b );
  const auto c = aig.create_pi();
  const auto ro0 = aig.create_ro();
  const auto f2 = aig.create_and( f1, ro0 );
  const auto ro1 = aig.create_ro();
  aig.create_po( aig.create_and( f2, !c ) );
  aig.create_ri( !aig.create_and( f1, ro1 ) );
  aig.create_ri( ro0 );

  mockturtle::register_t reg;
  reg.init = register_init::one;
  aig.set_register( 1, reg );

  aig.set_name( f1, "f1" );
  aig.set_name( c, "c" );
  aig.set_name( ro1, "ro1" );
  aig.set_output_name( 0, "y" );

  const auto result = write_and_read( aig );

  CHECK( result.num_pis() == 3u );
  CHECK( result.num_pos() == 1u );
  CHECK( result.num_registers() == 2u );
  CHECK( result.register_at( 1 ).init == register_init::one );
  /* the combinational part has the register outputs and inputs as further PIs and POs */
  CHECK( simulate<kitty::static_truth_table<5u>>( aig_network( result._storage ) ) == simulate<kitty::static_truth_table<5u>>( aig_network( aig._storage ) ) );

  CHECK( !result.has_name( result.make_signal( result.pi_at( 0 ) ) ) );
  CHECK( result.get_name( result.make_signal( result.pi_at( 2 ) ) ) == "c" );
  CHECK( result.get_name( result.make_signal( result.ro_at( 1 ) ) ) == "ro1" );
  CHECK( result.get_output_name( 0 ) == "y" );
}

TEST_CASE( "write long names into the AIGER symbol table", "[write_aiger]" )
{
  std::string const name( 5000u, 'x' );
  names_view<aig_network> aig;
  const auto a = aig.create_pi( name );
  aig.create_po( a, name );

  const auto result = write_and_read( aig );

  CHECK( result.get_name( result.make_signal( result.pi_at( 0 ) ) ) == name );
  CHECK( result.get_output_name( 0 ) == name );
}

TEST_CASE( "refuse networks that AIGER cannot represent", "[write_aiger]" )
{
  std::ostringstream out;

  sequential<aig_network> unpaired;
  unpaired.create_po( unpaired.create_ro() );
  CHECK_THROWS_AS( write_aiger( unpaired, out ), std::invalid_argument );

  for ( auto const& name : { std::string( "a\nb" ), std::string( "a\rb" ), std::string( "a\0b", 3u ) } )
  {
    names_view<aig_network> input, output;
    input.create_pi( name );
    output.create_po( output.create_pi(), name );
    CHECK_THROWS_AS( write_aiger( input, out ), std::invalid_argument );
    CHECK_THROWS_AS( write_aiger( output, out ), std::invalid_argument );
  }

  mig_network mig;
  mig.create_po( mig.create_maj( mig.create_pi(), mig.create_pi(), mig.create_pi() ) );
  CHECK_THROWS_AS( write_aiger( mig, out ), std::invalid_argument );

  CHECK( out.str().empty() );
}

TEST_CASE( "write a single output cone of a sequential AIG", "[write_aiger]" )
{
  sequential<aig_network> aig;
  const auto a = aig.create_pi();
  const auto b = aig.create_pi();
  const auto f1 = aig.create_and( a, b );
  aig.create_po( f1 );
  aig.create_po( a );

  std::ostringstream out;
  write_aiger( topo_view( aig, f1 ), out );

  CHECK( out.str() == "aig 3 2 0 1 1\n6\n\x02\x02"
                      "c" );
}

TEST_CASE( "keep an existing file if a network cannot be written", "[write_aiger]" )
{
  aig_network aig;
  const auto a = aig.create_pi();
  const auto b = aig.create_pi();
  const auto c = aig.create_pi();
  const auto root = aig.create_and( aig.create_and( a, b ), c );

  std::string const filename = "write_aiger_keep.aig";
  std::ofstream( filename ) << "content";
  /* the leaves do not cover the root */
  CHECK_THROWS_AS( write_aiger( cut_view<aig_network>( aig, std::vector<aig_network::signal>{ a, b }, root ), filename ), std::invalid_argument );

  std::string content;
  std::ifstream( filename ) >> content;
  CHECK( std::remove( filename.c_str() ) == 0 );
  CHECK( content == "content" );
}
