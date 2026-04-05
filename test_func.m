function [out1, out2, out3] = test_func(in1, in2, in3)
fprintf('%d\n',nargout);
out1 = in1;
out2 = in2;
out3 = in3;
fprintf('the value of nargout is %i', nargout);
end