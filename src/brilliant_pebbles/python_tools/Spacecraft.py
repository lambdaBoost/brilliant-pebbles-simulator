'''
AWP | Astrodynamics with Python by Alfonso Gonzalez
https://github.com/alfonsogonzalez/AWP
https://www.youtube.com/c/AlfonsoGonzalezSpaceEngineering

Spacecraft class definition
'''

# Python standard libraries
import os
import math as m

# 3rd party libraries
from scipy.integrate import solve_ivp
import spiceypy          as spice
import numpy             as np
import matplotlib.pyplot as plt
plt.style.use( 'dark_background' )

# AWP libraries

from . import orbit_calculations as oc
from . import numerical_tools    as nt
from . import plotting_tools     as pt
from . import planetary_data     as pd
from . import spice_data         as sd

def null_config():
	return {
		'cb'             : pd.earth,
		'date0'          : '2021-04-01',
		'et0'            : None,
		'frame'          : 'J2000',
		'orbit_state'    : [],
		'coes'           : [],
		'orbit_perts'    : {},
		'propagator'     : 'LSODA',
		'atol'           : 1e-6,
		'rtol'           : 1e-6,
		'stop_conditions': {},
		'print_stop'     : True,
		'dense_output'   : False,
		'mass0'          : 100, #kg
		'output_dir'     : '.',
		'propagate'      : True,
		'mass_burn_rate' : 0,
		'thrust_direction': [0,0,0], #[x,y,z]
		'thrust': 0,
		'thrust_duration': 0, #seconds
		'disable_deorbit': False #use for solid interceptions
	}

class Spacecraft:
	# furnsh()/str2et() repeat the same work for every propagation, so
	# remember them per process. keyed by kernel path / date string.
	_furnished_kernels = set()
	_et_cache = {}

	def __init__( self, config ):
		self.config = null_config()
		for key in config.keys():
			self.config[ key ] = config[ key ]

		if self.config['disable_deorbit']:
			self.config['cb'] = dict(self.config['cb']) #don't rewrite the shared body
			self.config['cb']['deorbit_altitude'] = 0

		self.orbit_perts = self.config[ 'orbit_perts' ]
		self.cb          = self.config[ 'cb' ]

		if self.config[ 'coes' ]:
			self.config[ 'orbit_state' ] = oc.coes2state( self.config[ 'coes' ],
				mu = self.config[ 'cb' ][ 'mu' ] )

		if type( self.config[ 'tspan' ] ) == str:
			self.config[ 'tspan' ] = float( self.config[ 'tspan'] ) *\
				oc.state2period( self.config[ 'orbit_state' ], self.cb[ 'mu' ] )

		self.state0       = np.zeros( 7 )
		self.state0[ :6 ] = self.config[ 'orbit_state' ]
		self.state0[  6 ] = self.config[ 'mass0' ]

		self.coes_calculated      = False
		self.latlons_calculated   = False
		self.altitudes_calculated = False
		self.ra_rp_calculated     = False
		self.eclipses_calculated  = False

		self.assign_stop_condition_functions()
		self.assign_orbit_perturbations_functions()
		self.load_spice_kernels()

		if self.config[ 'propagate' ]:
			self.propagate_orbit()

	def assign_stop_condition_functions( self ):
		'''
		The stop conditions methods are passed into scipy's solve_ivp
		function as events. The methods can have 2 attributes added to
		them that the solve_ivp function will use to stop propagation
		if the method returns a 0 crossing. In order for the propagation to
		stop, the "terminal" attribute must be set to True.
		For 0 crossings, the "direction" attribute will dictate which direction
		will trigger the stop condition.
		Positive    --> negative to positive 0 crossing
		Negative    --> positive to negative 0 crossing
		0 (default) --> both
		'''

		self.check_min_alt.__func__.direction   = -1
		self.check_max_alt.__func__.direction   =  1
		self.check_enter_SOI.__func__.direction = -1

		self.check_min_alt.__func__.terminal = True
		self.stop_condition_functions        = [ ]

		if 'min_alt' not in self.config[ 'stop_conditions' ].keys():
			self.config[ 'stop_conditions' ][ 'min_alt' ] =\
				self.cb[ 'deorbit_altitude' ]

		self.stop_conditions_map = {
			'min_alt'  : self.check_min_alt,
			'max_alt'  : self.check_max_alt,
			'enter_SOI': self.check_enter_SOI
			}

		for key in self.config[ 'stop_conditions' ].keys():
			method                   = self.stop_conditions_map[ key ]
			method.__func__.terminal = True
			self.stop_condition_functions.append( method )

	def assign_orbit_perturbations_functions( self ):
	
		self.orbit_perts_funcs_map = {
			'J2'      : self.calc_J2,
			'n_bodies': self.calc_n_bodies
		}
		self.orbit_perts_funcs = []

		for key in self.config[ 'orbit_perts' ]:
			self.orbit_perts_funcs.append( 
				self.orbit_perts_funcs_map[ key ] )

	def load_spice_kernels( self ):
		kernel = sd.leapseconds_kernel
		if kernel not in Spacecraft._furnished_kernels:
			spice.furnsh( kernel )
			Spacecraft._furnished_kernels.add( kernel )
		self.spice_kernels_loaded = [ kernel ]

		if self.config[ 'et0' ] is not None:
			self.et0 = self.config[ 'et0' ]
		else:
			date0 = self.config[ 'date0' ]
			et0   = Spacecraft._et_cache.get( date0 )
			if et0 is None:
				et0 = spice.str2et( date0 )
				Spacecraft._et_cache[ date0 ] = et0
			self.et0 = et0

	def check_min_alt( self, et, state ):
		return nt.norm( state[ :3 ] ) -\
			      self.cb[ 'radius' ] -\
			      self.config[ 'stop_conditions' ][ 'min_alt' ]

	def check_max_alt( self, et, state ):
		return nt.norm( state[ :3 ] ) -\
			      self.cb[ 'radius' ] -\
			      self.config[ 'stop_conditions' ][ 'max_alt' ]

	def check_enter_SOI( self, et, state ):
		body      = self.config[ 'stop_conditions' ][ 'enter_SOI' ]
		r_cb2body = spice.spkgps( body[ 'SPICE_ID' ], et,
						self.config[ 'frame' ], self.cb[ 'SPICE_ID' ] )[ 0 ]
		r_sc2body = r_cb2body - state[ :3 ]

		return nt.norm( r_sc2body ) - body[ 'SOI' ]

	def print_stop_condition( self, parameter ):
		print( f'Spacecraft has reached {parameter}.' )

	def calc_n_bodies( self, et, state ):
		a = np.zeros( 3 )
		for body in self.config[ 'orbit_perts' ][ 'n_bodies' ]:
			r_cb2body  = spice.spkgps( body[ 'SPICE_ID' ], et,
				self.config[ 'frame' ], self.cb[ 'SPICE_ID' ] )[ 0 ]
			r_sc2body = r_cb2body - state[ :3 ]

			a += body[ 'mu' ] * (\
				 r_sc2body / nt.norm( r_sc2body ) ** 3 -\
				 r_cb2body / nt.norm( r_cb2body ) ** 3 )
		return a

	def calc_J2( self, et, state ):
		cb     = self.cb
		z2     = state[ 2 ] ** 2
		norm_r = nt.norm( state[ :3 ] )
		r2     = norm_r ** 2
		tx     = state[ 0 ] / norm_r * ( 5 * z2 / r2 - 1 )
		ty     = state[ 1 ] / norm_r * ( 5 * z2 / r2 - 1 )
		tz     = state[ 2 ] / norm_r * ( 5 * z2 / r2 - 3 )
		return 1.5 * cb[ 'J2' ] * cb[ 'mu' ] *\
			   cb[ 'radius' ] ** 2 \
			 / r2 ** 2 * np.array( [ tx, ty, tz ] )
        

	def diffy_q( self, et, state ):
		rx, ry, rz, vx, vy, vz, mass = state
		config    = self.config
		cb_mu     = self.cb[ 'mu' ]
		r         = np.array( [ rx, ry, rz ] )
		mass_dot  = config['mass_burn_rate']
		state_dot = np.zeros( 7 )
		#et already counts from the epoch: solve_ivp is given (et0, et0 + tspan)

		a = -r * cb_mu / nt.norm( r ) ** 3

		for pert in self.orbit_perts_funcs:
			a += pert( et, state )

		#add thrust
		#an absolute hack. applies thrust in x,y,z frame. But what do youknow? At the point we apply it that correcponds to the crafts principal axes!
		if config['thrust'] >0 and (et - self.et0) <= config['thrust_duration']:
			#a += config['thrust_direction']*nt.normed([ vx, vy, vz ])*config['thrust']/mass/1000
			a += config['thrust_direction']/mass/1000
			
				

	
		state_dot[ :3  ] = [ vx, vy, vz ]
		state_dot[ 3:6 ] = a
		state_dot[ 6   ] = mass_dot
		return state_dot

	def propagate_orbit( self ):
		print( 'Propagating orbit..' )

		self.ode_sol = solve_ivp(
			fun          = self.diffy_q,
			t_span       = ( self.et0, self.et0 + self.config[ 'tspan' ] ),
			y0           = self.state0,
			method       = self.config[ 'propagator' ],
			events       = self.stop_condition_functions,
			rtol         = self.config[ 'rtol' ],
			atol         = self.config[ 'atol' ],
			dense_output = self.config[ 'dense_output' ] )

		self.states  = self.ode_sol.y.T
		self.ets     = self.ode_sol.t
		self.n_steps = self.states.shape[ 0 ]

	def calc_altitudes( self ):
		self.altitudes = np.linalg.norm( self.states[ :, :3 ], axis = 1 ) -\
						self.cb[ 'radius' ]
		self.altitudes_calculated = True

	def calc_coes( self ):
		print( 'Calculating COEs..' )
		self.coes = np.zeros( ( self.n_steps, 6 ) )

		for n in range( self.n_steps ):
			self.coes[ n, : ] = oc.state2coes( 
				self.states[ n, :6 ], { 'mu': self.cb[ 'mu' ] } )
			
		self.coes_rel        = self.coes[ : ] - self.coes[ 0, : ]
		self.coes_calculated = True

	def calc_apoapses_periapses( self ):
		if not self.coes_calculated:
			self.calc_coes()

		self.apoapses  = self.coes[ :, 0 ] * ( 1 + self.coes[ :, 1 ] )
		self.periapses = self.coes[ :, 0 ] * ( 1 - self.coes[ :, 1 ] )

		self.ra_rp_calculated = True

	def calc_latlons( self ):
		self.latlons = nt.cart2lat( self.states[ :, :3 ],
			self.config[ 'frame' ], self.cb[ 'body_fixed_frame' ], self.ets )
		self.latlons_calculated = True

	def calc_eclipses( self, method = 'either', v = False, vv = False ):
		self.eclipse_array = oc.calc_eclipse_array(
			self.ets, self.states[ :, :3 ],
			self.cb, self.config[ 'frame'] )
		self.eclipses = oc.find_eclipses( self.ets, self.eclipse_array,
			method, v, vv )
		self.eclipses_calculated = True

	def plot_eclipse_array( self, args = { 'show': True } ):
		if not self.eclipses_calculated:
			self.calc_eclipse_array()

		pt.plot_eclipse_array( self.ets, self.eclipse_array, args )

	def plot_3d( self, args = { 'show': True, 'elevation':0, 'azimuth':0 } ):
		pt.plot_orbits( [ self.states[ :, :3 ] ], args )

	def plot_groundtracks( self, args = { 'show': True } ):
		if not self.latlons_calculated:
			self.calc_latlons()

		pt.plot_groundtracks( [ self.latlons ], args )

	def plot_coes( self, args = { 'show': True }, step = 1 ):
		if not self.coes_calculated:
			self.calc_coes()

		pt.plot_coes( self.ets[ ::step ], [ self.coes[ ::step ] ],
			args )

	def plot_states( self, args = { 'show': True } ):
		pt.plot_states( self.ets, self.states[ :, :6 ], args )

	def plot_altitudes( self, args = { 'show': True } ):
		if not self.altitudes_calculated:
			self.calc_altitudes()

		pt.plot_altitudes( self.ets, [ self.altitudes ], args )
