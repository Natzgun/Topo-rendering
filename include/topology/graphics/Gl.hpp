#pragma once
// Linux desktop OpenGL exports core entry points through libGL.
// A Windows port should replace this header with a loader such as GLAD.
#ifndef GL_GLEXT_PROTOTYPES
#define GL_GLEXT_PROTOTYPES
#endif
#include <GL/glcorearb.h>
