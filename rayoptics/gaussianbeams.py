import numpy as np

class GaussianBeam:

    def __init__(self, w0, P0, z0=0, n=1., wavelength=550.):
        
        self.w0 = w0    # Beam waist radius
        self.P0 = P0    # Peak power of the beam
        self.z0 = z0    # Position of the beam waist along the propagation axis
        self.n  = n     # Refractive index of the beam propagation medium
        
        self.zR = n*np.pi*w0**2/wavelength  # Defining the Rayleigh range of the Gaussian beam
        
        self.wavelength = wavelength  # Wavelength of the beam


    def beamRadius(self, z):
        
        return self.w0 * np.sqrt(1 + (z - self.z0)**2 / self.zR**2)


    def beamIntensity(self, z, r):

        w = self.beamRadius(z)
        I = 2*self.P0 / (np.pi*w**2)
        return I * np.exp(-2*r**2 / w**2)

    
    def divergenceAngle(self, z):
        
        divFarField = self.wavelength / (self.n*np.pi*self.w0)
        return divFarField * ( (z / self.zR) / self.beamRadius(z) )


    def wavefrontCurvature(self, z):
        
        if z == self.z0:
            return np.inf  # At the waist, curvature is infinite (flat wavefront)
        else:
            return (z - self.z0) * (1 + (self.zR / (z - self.z0))**2)
