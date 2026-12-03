import numpy as np


def complex_to_real(Matrix):
    real_val = []
    complex_val = []
    for i in range(2):
        for j in range(2):
            real_val.append(np.real(Matrix[i][j]))
            complex_val.append(np.imag(Matrix[i][j]))
    return np.concatenate((real_val,complex_val))


def real_to_complex(vector):
    matrix = np.zeros((2,2), dtype=complex)
    matrix[0, 0] = vector[0] + 1j * vector[4]
    matrix[0, 1] = vector[1] + 1j * vector[5]
    matrix[1, 0] = vector[2] + 1j * vector[6]
    matrix[1, 1] = vector[3] + 1j * vector[7]
    return matrix


def combine_vectors(v1,v2,v3,v4):
    return np.concatenate((v1,v2,v3,v4))

def split_vectors(vector):
    return vector[:8], vector[8:16], vector[16:24], vector[24:]


#Function that converts the 2x2 matrices gamma, gamma_tilde, omega and omega_tilde into one 32 component vector.
def matrixes_to_vector(gamma,gamma_tilde,omega,omega_tilde):
    v1,v2,v3,v4 = complex_to_real(gamma),complex_to_real(gamma_tilde),complex_to_real(omega),complex_to_real(omega_tilde)  #Converts all the matrices into 4 vector with size 8
    return combine_vectors(v1,v2,v3,v4)                                                                                    #Combines the vectors into one vector with size 32

#Function that convertd a vector with size 32 into four 2x2 matrices
def vector_to_matrix(vector):
    v1,v2,v3,v4 = split_vectors(vector)                                                             #Split the vector into 4 vectors with size 8
    g,gt,b,bt = real_to_complex(v1),real_to_complex(v2),real_to_complex(v3),real_to_complex(v4)     #Converts each vector into a 2x2 matrix
    return g,gt,b,bt
