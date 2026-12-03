import numpy as np
from scipy import integrate

from .riccati import vector_to_matrix


#Function that calculates the normilization matrix N
def N(gamma,gamma_tilde):
    I = np.identity(2)
    return np.linalg.inv(I - (gamma @ gamma_tilde))

#Function that calculates the normilization matrix N_tilde
def N_tilde(gamma,gamma_tilde):
    I = np.identity(2)
    return np.linalg.inv(I - (gamma_tilde @ gamma))


#Function that calculates the Green function
def green_function(gamma,gamma_tilde):
    I = np.identity(2)


    #Calculates the four corners of the green matrix
    g_top_left = 2 * N(gamma, gamma_tilde) - I
    g_top_right = 2 * ((N(gamma, gamma_tilde) @ gamma))
    g_bottom_left = -2 * ((N_tilde(gamma, gamma_tilde) @ gamma_tilde))
    g_bottom_right = -2 * N_tilde(gamma, gamma_tilde) + I
    green = np.block([[g_top_left, g_top_right], [g_bottom_left, g_bottom_right]])

    return green



#Function that calculates the density of states
def density_of_states(v):

    #Extract gamma and gamma_tilde from the vector.
    gamma, gamma_tilde, _, _ = vector_to_matrix(v)
    I = np.identity(2)

    rho_3 = np.block([[I, np.zeros((2, 2))], [np.zeros((2, 2)), -I]])   #Define the third Pauli matrix.
    green_matrix = green_function(gamma, gamma_tilde)                   #Green function

    DOS = np.real(np.trace((rho_3 @ green_matrix)))

    return DOS / 4


#Function that calculates the current integrand
def integrand_current(v):
    gamma, gamma_tilde, omega, omega_tilde = vector_to_matrix(v)                    #Splitting the vector into gamma, gamma_tilde, omega and omega_tilde
    I = np.identity(2)
    green = green_function(gamma, gamma_tilde)                                      #Green function
    rho_3 = np.block([[I, np.zeros((2, 2))], [np.zeros((2, 2)), -I]])               #Defining the third Pauli matrix

    #Calculate the normilization matrices and their derivatives
    N_val = N(gamma,gamma_tilde)
    N_tilde_val = N_tilde(gamma,gamma_tilde)
    dN = N_val @ (omega @ gamma_tilde + gamma @ omega_tilde) @ N_val
    dN_tilde = N_tilde_val @ (omega_tilde @ gamma + gamma_tilde @ omega) @ N_tilde_val

    #Calculate the derivative of the Green function according to equation (21)
    dgreen = 2 * np.block([[dN,N_val @ omega + dN @ gamma],[-N_tilde_val @ omega_tilde - dN_tilde @ gamma_tilde,-dN_tilde]])

    return np.real(np.trace(rho_3 @ (green @ dgreen - dgreen @ green)))     #Return the current integrand


#Calcultes the current density
def current_integral(current,eps_vals):
    if eps_vals[0] > eps_vals[-1]:
        current, eps_vals = current[::-1], eps_vals[::-1]
    return integrate.simpson(current, x=eps_vals)
