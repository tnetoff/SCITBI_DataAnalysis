classdef ctsAcquireListener < handle
    %Intended to run/plot baseline recordings in background
    %Currently runs foreground sessions in loop, kill with Ctrl-C
   methods
       function obj = ctsAcquireListener(expObj)
           addlistener(expObj,'ctsAcquireOn',@ctsAcquireListener.handleEvnt);
       end
   end
   methods (Static)
       function handleEvnt(src,~)
           ctsAcquire = src.ctsAcquire;
           while(ctsAcquire)
               src.baselineRec(src.ctsAcquireLength,1);
               ctsAcquire = src.ctsAcquire;
               pause(.01)
           end
       end
   end
end