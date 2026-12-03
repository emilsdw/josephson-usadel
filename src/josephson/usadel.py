import numpy as np

from .riccati import complex_to_real, combine_vectors, vector_to_matrix


def derivative_of_vector(v,eps,delta):
    #Split the vector V into the Ricatti matrices
    gamma, gamma_tilde, omega, omega_tilde = vector_to_matrix(v)

    I = np.identity(2)
    N = np.linalg.inv(I - np.dot(gamma, gamma_tilde))         #normilization matrix N
    N_tilde = np.linalg.inv(I - np.dot(gamma_tilde, gamma))   #normilization matrix N_tilde

    #The derivatives of the Ricatti matrices acording to equation (9), (10), (11) and (12)
    dgamma = omega
    dgamma_tilde = omega_tilde
    domega = -2j* (eps + 1j * delta) * gamma - 2 * np.dot(np.dot(np.dot(omega, N_tilde), gamma_tilde), omega)
    domega_tilde = -2j* (eps + 1j * delta) * gamma_tilde - 2 * np.dot(np.dot(np.dot(omega_tilde, N), gamma), omega_tilde)

    # Convert each derivative matrix back to an 8-component real vector.
    dgamma_vec = complex_to_real(dgamma)
    dgamma_tilde_vec = complex_to_real(dgamma_tilde)
    domega_vec = complex_to_real(domega)
    domega_tilde_vec = complex_to_real(domega_tilde)

    # Combine into a single 32-component vector.
    dv_dx = combine_vectors(dgamma_vec, dgamma_tilde_vec, domega_vec, domega_tilde_vec)
    return dv_dx


#Function that calculates the dreiavtive of each row of the matrix
def fun(x,vec,eps,delta):
    dv_dx_matrix = np.zeros_like(vec)

    for i in range(vec.shape[1]):
        dv_dx_matrix[:,i] = derivative_of_vector(vec[:,i],eps, delta)
    return dv_dx_matrix


#Function that calculates the boundary conditions, i.e equations (13), (14), (15) and (16) when the Ricatti matrixes = 0
def bc_0(v_L, v_R, l, zeta = 3):

    #Splitting the vectors into gamma, gamma_tilde, omega and omega_tilde for the left and right side of the normal metal
    gamma_0, gamma_tilde_0, omega_0, omega_tilde_0 = vector_to_matrix(v_L)
    gamma_l, gamma_tilde_l, omega_l, omega_tilde_l = vector_to_matrix(v_R)

    #Calculating the boundary conditions for the left and the right side
    BC_L_1 = omega_0 - 1/(zeta * l) * gamma_0
    BC_L_2 = omega_tilde_0 - 1/(zeta * l) * gamma_tilde_0
    BC_R_1 = omega_l + 1/(zeta * l) * gamma_l
    BC_R_2 = omega_tilde_l + 1/(zeta * l) * gamma_tilde_l

    #Converting the matrices to vectors
    BC_L_1_vec = complex_to_real(BC_L_1)
    BC_L_2_vec = complex_to_real(BC_L_2)
    BC_R_1_vec = complex_to_real(BC_R_1)
    BC_R_2_vec = complex_to_real(BC_R_2)

    return np.concatenate((BC_L_1_vec, BC_L_2_vec, BC_R_1_vec, BC_R_2_vec)) #Combining the 4 vectors into 1 vector


#Function that calculates the variables in the Ricatti matrix
def Ricatti_variables(eps,delta):
    d_pluss = np.atanh(1/(eps+1j*delta))
    d_minus = np.atanh(-1/(eps+1j*delta))

    s_pluss = np.sinh(d_pluss)
    s_minus = np.sinh(d_minus)

    c_pluss = np.cosh(d_pluss)
    c_minus = np.cosh(d_minus)

    return s_pluss,s_minus,c_pluss,c_minus

#Function that calculates the boundary conditions, i.e equations (13), (14), (15) and (16)
def bc(v_0, v_l, l, delta, eps, phi_L, phi_R, zeta = 3):

    I = np.identity(2)

    #Splitting the vectors into gamma, gamma_tilde, omega and omega_tilde for the left and right side of the normal metal
    gamma_0, gamma_tilde_0, omega_0, omega_tilde_0 = vector_to_matrix(v_0)
    gamma_l, gamma_tilde_l, omega_l, omega_tilde_l = vector_to_matrix(v_l)

    s_pluss,s_minus,c_pluss,c_minus = Ricatti_variables(eps,delta)


    #Ricatti matrices for the left and the right side
    gamma_L = np.array([[0, s_pluss / (1+c_pluss)], [s_minus / (1+c_minus), 0]]) * np.exp(1j * phi_L)
    gamma_tilde_L = np.array([[0, s_minus / (1+c_minus)], [s_pluss / (1+c_pluss), 0]]) * np.exp(-1j * phi_L)
    gamma_R = np.array([[0, s_pluss / (1+c_pluss)], [s_minus / (1+c_minus), 0]]) * np.exp(1j * phi_R)
    gamma_tilde_R = np.array([[0, s_minus / (1+c_minus)], [s_pluss / (1+c_pluss), 0]]) * np.exp(-1j * phi_R)


    #Calculating the nomilization matrices
    N_L = np.linalg.inv(I - gamma_L @ gamma_tilde_L)
    N_tilde_L = np.linalg.inv(I - gamma_tilde_L @ gamma_L)
    N_R = np.linalg.inv(I - gamma_R @ gamma_tilde_R)
    N_tilde_R = np.linalg.inv(I - gamma_tilde_R @ gamma_R)


    #Calculating the boundary conditions for the left and the right side
    BC_L_1 = omega_0 + 1/(zeta * l) * (I - gamma_0 @ gamma_tilde_L) @ N_L @ (gamma_L - gamma_0)
    BC_L_2 = omega_tilde_0 + 1/(zeta * l) * (I - gamma_tilde_0 @ gamma_L) @ N_tilde_L @ (gamma_tilde_L - gamma_tilde_0)
    BC_R_1 = omega_l - 1/(zeta * l) * (I - gamma_l @ gamma_tilde_R) @ N_R @ (gamma_R - gamma_l)
    BC_R_2 = omega_tilde_l - 1/(zeta * l) * (I - gamma_tilde_l @ gamma_R) @ N_tilde_R @ (gamma_tilde_R - gamma_tilde_l)

    #Converting the matrices to vectors
    BC_L_1_vec = complex_to_real(BC_L_1)
    BC_L_2_vec = complex_to_real(BC_L_2)
    BC_R_1_vec = complex_to_real(BC_R_1)
    BC_R_2_vec = complex_to_real(BC_R_2)

    return np.concatenate((BC_L_1_vec, BC_L_2_vec, BC_R_1_vec, BC_R_2_vec))  #Combining the 4 vectors into 1 vector
