function z_est=QPSK_Decode(input) 
    real_output = sign(real(input));
    imaginary_output = sign(imag(input));
    z_est=real_output+1j*imaginary_output;
end