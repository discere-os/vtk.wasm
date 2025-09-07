// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkOpenGLShaderCache.h"
#include "vtk_glad.h"

#include "vtkObjectFactory.h"
#include "vtkOpenGLHelper.h"
#include "vtkOpenGLRenderWindow.h"
#include "vtkShader.h"
#include "vtkShaderProgram.h"

#include <sstream>
#include <cstdint>
#include <chrono>

#include "vtksys/MD5.h"
#include "xxhash.h"

#include "vtkStringToken.h"
auto gTotalTime = std::chrono::duration<double, std::micro>(0);
int gCount = 0;




#if defined(_MSC_VER)

#define FORCE_INLINE    __forceinline

#include <stdlib.h>

#define ROTL32(x,y)    _rotl(x,y)
#define ROTL64(x,y)    _rotl64(x,y)

#define BIG_CONSTANT(x) (x)

// Other compilers

#else    // defined(_MSC_VER)

#define    FORCE_INLINE inline __attribute__((always_inline))

#
FORCE_INLINE uint32_t getblock32 ( const uint32_t * p, int i )
{
  return p[i];
}

inline uint32_t rotl32 ( uint32_t x, int8_t r )
{
  return (x << r) | (x >> (32 - r));
}
#define ROTL32(x,y)    rotl32(x,y)
#define BIG_CONSTANT(x) (x##LLU)
#endif // !defined(_MSC_VER)


#ifndef XXHASHCT_XXH32_HPP
#define XXHASHCT_XXH32_HPP


struct xxh32 {
  static constexpr uint32_t hash (const char *input, uint32_t len, uint32_t seed) {
        return finalize((len >= 16 ? h16bytes(input, len, seed) : seed + PRIME5) + len, (input) + (len & ~0xF), len & 0xF);
    }

private:
  static constexpr uint32_t PRIME1 = 0x9E3779B1U;
  static constexpr uint32_t PRIME2 = 0x85EBCA77U;
  static constexpr uint32_t PRIME3 = 0xC2B2AE3DU;
  static constexpr uint32_t PRIME4 = 0x27D4EB2FU;
  static constexpr uint32_t PRIME5 = 0x165667B1U;

  // 32-bit rotate left.
  static constexpr uint32_t rotl (uint32_t x, int r) {
    return ((x << r) | (x >> (32 - r)));
  }
  // Normal stripe processing routine.
  static constexpr uint32_t round (uint32_t acc, const uint32_t input) {
    return rotl(acc + (input * PRIME2), 13) * PRIME1;
  }

  static constexpr uint32_t avalanche_step (const uint32_t h, const int rshift, const uint32_t prime) {
    return (h ^ (h >> rshift)) * prime;
  }
  // Mixes all bits to finalize the hash.
  static constexpr uint32_t avalanche (const uint32_t h) {
    return avalanche_step(avalanche_step(avalanche_step(h, 15, PRIME2), 13, PRIME3), 16, 1);
  }

#ifdef XXH32_BIG_ENDIAN
  static constexpr uint32_t endian32 (const char*v) {
        return uint32_t(uint8_t(v[3]))|(uint32_t(uint8_t(v[2]))<<8)
               |(uint32_t(uint8_t(v[1]))<<16)|(uint32_t(uint8_t(v[0]))<<24);
    }
#else
  static constexpr uint32_t endian32 (const char *v) {
    return uint32_t(uint8_t(v[0]))|(uint32_t(uint8_t(v[1])) << 8)
        |(uint32_t(uint8_t(v[2])) << 16)|(uint32_t(uint8_t(v[3])) << 24);
    }
#endif // XXH32_BIG_ENDIAN

  static constexpr uint32_t fetch32 (const char *p, const uint32_t v) {
    return round(v, endian32(p));
  }

  // Processes the last 0-15 bytes of p.
  static constexpr uint32_t finalize (const uint32_t h, const char *p, uint32_t len) {
    return
      (len >= 4) ? finalize(rotl(h + (endian32(p) * PRIME3), 17) * PRIME4, p + 4, len - 4) :
      (len > 0)  ? finalize(rotl(h + (uint8_t(*p) * PRIME5), 11) * PRIME1, p + 1, len - 1) :
      avalanche(h);
  }

  static constexpr uint32_t h16bytes (const char *p, uint32_t len, const uint32_t v1, const uint32_t v2, const uint32_t v3, const uint32_t v4) {
    return
      (len >= 16) ? h16bytes(p + 16, len - 16, fetch32(p, v1), fetch32(p+4, v2), fetch32(p+8, v3), fetch32(p+12, v4)) :
      rotl(v1, 1) + rotl(v2, 7) + rotl(v3, 12) + rotl(v4, 18);
  }
  static constexpr uint32_t h16bytes (const char *p, uint32_t len, const uint32_t seed) {
    return h16bytes(p, len, seed + PRIME1 + PRIME2, seed + PRIME2, seed, seed - PRIME1);
  }
};

#endif 

FORCE_INLINE uint32_t fmix32 ( uint32_t h )
{
  h ^= h >> 16;
  h *= 0x85ebca6b;
  h ^= h >> 13;
  h *= 0xc2b2ae35;
  h ^= h >> 16;

  return h;
}

void MurmurHash3_x86_128 ( const void * key, const int len,
  uint32_t seed, void * out )
{
const uint8_t * data = (const uint8_t*)key;
const int nblocks = len / 16;

uint32_t h1 = seed;
uint32_t h2 = seed;
uint32_t h3 = seed;
uint32_t h4 = seed;

const uint32_t c1 = 0x239b961b; 
const uint32_t c2 = 0xab0e9789;
const uint32_t c3 = 0x38b34ae5; 
const uint32_t c4 = 0xa1e38b93;

//----------
// body

const uint32_t * blocks = (const uint32_t *)(data + nblocks*16);

for(int i = -nblocks; i; i++)
{
uint32_t k1 = getblock32(blocks,i*4+0);
uint32_t k2 = getblock32(blocks,i*4+1);
uint32_t k3 = getblock32(blocks,i*4+2);
uint32_t k4 = getblock32(blocks,i*4+3);

k1 *= c1; k1  = ROTL32(k1,15); k1 *= c2; h1 ^= k1;

h1 = ROTL32(h1,19); h1 += h2; h1 = h1*5+0x561ccd1b;

k2 *= c2; k2  = ROTL32(k2,16); k2 *= c3; h2 ^= k2;

h2 = ROTL32(h2,17); h2 += h3; h2 = h2*5+0x0bcaa747;

k3 *= c3; k3  = ROTL32(k3,17); k3 *= c4; h3 ^= k3;

h3 = ROTL32(h3,15); h3 += h4; h3 = h3*5+0x96cd1c35;

k4 *= c4; k4  = ROTL32(k4,18); k4 *= c1; h4 ^= k4;

h4 = ROTL32(h4,13); h4 += h1; h4 = h4*5+0x32ac3b17;
}

//----------
// tail

const uint8_t * tail = (const uint8_t*)(data + nblocks*16);

uint32_t k1 = 0;
uint32_t k2 = 0;
uint32_t k3 = 0;
uint32_t k4 = 0;

switch(len & 15)
{
case 15: k4 ^= tail[14] << 16;
case 14: k4 ^= tail[13] << 8;
case 13: k4 ^= tail[12] << 0;
k4 *= c4; k4  = ROTL32(k4,18); k4 *= c1; h4 ^= k4;

case 12: k3 ^= tail[11] << 24;
case 11: k3 ^= tail[10] << 16;
case 10: k3 ^= tail[ 9] << 8;
case  9: k3 ^= tail[ 8] << 0;
k3 *= c3; k3  = ROTL32(k3,17); k3 *= c4; h3 ^= k3;

case  8: k2 ^= tail[ 7] << 24;
case  7: k2 ^= tail[ 6] << 16;
case  6: k2 ^= tail[ 5] << 8;
case  5: k2 ^= tail[ 4] << 0;
k2 *= c2; k2  = ROTL32(k2,16); k2 *= c3; h2 ^= k2;

case  4: k1 ^= tail[ 3] << 24;
case  3: k1 ^= tail[ 2] << 16;
case  2: k1 ^= tail[ 1] << 8;
case  1: k1 ^= tail[ 0] << 0;
k1 *= c1; k1  = ROTL32(k1,15); k1 *= c2; h1 ^= k1;
};

//----------
// finalization

h1 ^= len; h2 ^= len; h3 ^= len; h4 ^= len;

h1 += h2; h1 += h3; h1 += h4;
h2 += h1; h3 += h1; h4 += h1;

h1 = fmix32(h1);
h2 = fmix32(h2);
h3 = fmix32(h3);
h4 = fmix32(h4);

h1 += h2; h1 += h3; h1 += h4;
h2 += h1; h3 += h1; h4 += h1;

((uint32_t*)out)[0] = h1;
((uint32_t*)out)[1] = h2;
((uint32_t*)out)[2] = h3;
((uint32_t*)out)[3] = h4;
}

static inline uint32_t murmur_32_scramble(uint32_t k) {
  k *= 0xcc9e2d51;
  k = (k << 15) | (k >> 17);
  k *= 0x1b873593;
  return k;
}
uint32_t murmur3_32(const uint8_t* key, size_t len, uint32_t seed)
{
  uint32_t h = seed;
  uint32_t k;
  /* Read in groups of 4. */
  for (size_t i = len >> 2; i; i--) {
      // Here is a source of differing results across endiannesses.
      // A swap here has no effects on hash properties though.
      memcpy(&k, key, sizeof(uint32_t));
      key += sizeof(uint32_t);
      h ^= murmur_32_scramble(k);
      h = (h << 13) | (h >> 19);
      h = h * 5 + 0xe6546b64;
  }
  /* Read the rest. */
  k = 0;
  for (size_t i = len & 3; i; i--) {
      k <<= 8;
      k |= key[i - 1];
  }
  // A swap is *not* necessary here because the preceding loop already
  // places the low bytes in the low places according to whatever endianness
  // we use. Swaps only apply when the memory is copied in a chunk.
  h ^= murmur_32_scramble(k);
  /* Finalize. */
  h ^= len;
  h ^= h >> 16;
  h *= 0x85ebca6b;
  h ^= h >> 13;
  h *= 0xc2b2ae35;
  h ^= h >> 16;
  return h;
}

VTK_ABI_NAMESPACE_BEGIN
class vtkOpenGLShaderCache::Private
{
public:
  vtksysMD5* md5;

  // map of hash to shader program structs
  std::map<std::string, vtkShaderProgram*> ShaderPrograms;

  Private() { md5 = vtksysMD5_New(); }

  ~Private() { vtksysMD5_Delete(this->md5); }

  //-----------------------------------------------------------------------------
  void ComputeMD5(std::initializer_list<const char*> contents, std::string& hash)
  {
    auto start = std::chrono::high_resolution_clock::now();
#if 0 // md5 case
    unsigned char digest[16];
    char md5Hash[33];
    md5Hash[32] = '\0';

    vtksysMD5_Initialize(this->md5);
    for (const auto& content : contents)
    {
      if (content)
      {
        vtksysMD5_Append(this->md5, reinterpret_cast<const unsigned char*>(content),
          static_cast<int>(strlen(content)));
      }
    }
    vtksysMD5_Finalize(this->md5, digest);
    vtksysMD5_DigestToHex(digest, md5Hash);

    hash = md5Hash;
#elif 0 // xxhash case
    uint32_t seed = 42;

    uint32_t result = seed;
    for (const auto& content : contents)
    {
      if (content)
      {
        result = xxh32::hash(content, static_cast<uint32_t>(strlen(content)), result);
      }
    }
    char xxHash[9];
    snprintf(xxHash, sizeof(xxHash), "%08x", result);
    hash = xxHash;
#elif 0 // murmur3 case
    uint32_t seed = 42;

    uint32_t result[4] = { seed, seed, seed, seed };
    for (const auto& content : contents)
    {
      if (content)
      {
        //reuse the result[0] as the seed for the next iteration
        MurmurHash3_x86_128(content, static_cast<int>(strlen(content)), result[0], result);
      }
    }
    char murmurHash[33];
    snprintf(murmurHash, sizeof(murmurHash), "%08x%08x%08x%08x", result[0], result[1], result[2], result[3]);
    hash = murmurHash;
  #elif 0 //xxhash128
    XXH128_hash_t result;
    XXH128_canonical_t canonical;

    XXH3_state_t* state = XXH3_createState();
    XXH3_128bits_reset(state);

    for (const auto& content : contents)
    {
      if (content)
      {
        XXH3_128bits_update(state, content, strlen(content));
      }
    }

    result = XXH3_128bits_digest(state);
    XXH3_freeState(state);
    XXH128_canonicalFromHash(&canonical, result);
    char xxHash[33];
    snprintf(xxHash, sizeof(xxHash), "%08x%08x%08x%08x", canonical.digest[0], canonical.digest[1], canonical.digest[2], canonical.digest[3]);
    hash = xxHash;
  #elif 1
    vtkStringToken::Hash combinedHash = 0;
    for(const auto& content : contents)
    {
        vtkStringToken token(content);
        combinedHash ^= token.GetId();
    }
    char hashBuffer[9];
    snprintf(hashBuffer, sizeof(hashBuffer), "%08x", combinedHash);
    hash = hashBuffer;
#endif
    auto end = std::chrono::high_resolution_clock::now();
    
    std::chrono::duration<double, std::micro> duration = end - start;
    gTotalTime += duration;
    gCount++;
    double averageTime = gTotalTime.count() / gCount;
    std::cout << "Average time taken for ComputeMD5: " << averageTime << " micro seconds" << std::endl;
  }
};

//------------------------------------------------------------------------------
vtkStandardNewMacro(vtkOpenGLShaderCache);

//------------------------------------------------------------------------------
vtkOpenGLShaderCache::vtkOpenGLShaderCache()
  : Internal(new Private)
{
  this->LastShaderBound = nullptr;
  this->OpenGLMajorVersion = 0;
  this->OpenGLMinorVersion = 0;
  this->SyncGLSLShaderVersion = false;
}

//------------------------------------------------------------------------------
vtkOpenGLShaderCache::~vtkOpenGLShaderCache()
{
  typedef std::map<std::string, vtkShaderProgram*>::const_iterator SMapIter;
  SMapIter iter = this->Internal->ShaderPrograms.begin();
  for (; iter != this->Internal->ShaderPrograms.end(); ++iter)
  {
    iter->second->Delete();
  }

  delete this->Internal;
}

// perform System and Output replacements
unsigned int vtkOpenGLShaderCache::ReplaceShaderValues(std::string& VSSource, std::string& FSSource,
  std::string& GSSource, std::string& TCSSource, std::string& TESSource)
{
  // first handle renaming any Fragment shader inputs
  // if we have a geometry shader. By default fragment shaders
  // assume their inputs come from a Vertex Shader. When we
  // have a Geometry shader we rename the fragment shader inputs
  // to come from the geometry shader
  if (!GSSource.empty())
  {
    vtkShaderProgram::Substitute(FSSource, "VSOut", "GSOut");
  }
  // otherwise, if there is a tessellation evaluation shader, rename the inputs
  // to come from TES.
  else if (!TESSource.empty())
  {
    vtkShaderProgram::Substitute(FSSource, "VSOut", "TESOut");
  }

#ifdef GL_ES_VERSION_3_0
  std::string version = "#version 300 es\n";
#else
  if (!this->OpenGLMajorVersion)
  {
    this->OpenGLMajorVersion = 3;
    this->OpenGLMinorVersion = 2;
    glGetIntegerv(GL_MAJOR_VERSION, &this->OpenGLMajorVersion);
    glGetIntegerv(GL_MINOR_VERSION, &this->OpenGLMinorVersion);
  }

  std::string version = "#version 150\n";
  if (this->OpenGLMajorVersion == 3)
  {
    if (this->OpenGLMinorVersion == 1)
    {
      version = "#version 140\n";
    }
    else if (this->SyncGLSLShaderVersion && this->OpenGLMinorVersion > 2)
    {
      std::stringstream ss;
      ss << "#version " << this->OpenGLMajorVersion << this->OpenGLMinorVersion << "0\n";
      version = ss.str();
    }
  }
  else if (this->SyncGLSLShaderVersion)
  {
    std::stringstream ss;
    ss << "#version " << this->OpenGLMajorVersion << this->OpenGLMinorVersion << "0\n";
    version = ss.str();
  }
#endif

  vtkShaderProgram::Substitute(VSSource, "//VTK::System::Dec",
    version +
      "#ifndef GL_ES\n"
      "#define highp\n"
      "#define mediump\n"
      "#define lowp\n"
#ifdef GL_ES_VERSION_3_0
      "#else\n"
      "#define texelFetchBuffer(a,b) texelFetch(a, Get2DIndexFrom1DIndex(b, textureSize(a, 0)), "
      "0)\n"
#else
      "#define texelFetchBuffer texelFetch\n"
#endif
      "#endif // GL_ES\n"
      "#define attribute in\n" // to be safe
      "#define varying out\n"  // to be safe
#ifdef GL_ES_VERSION_3_0
      "ivec2 Get2DIndexFrom1DIndex(int idx, ivec2 texSize)\n"
      "{\n"
      "  int w = texSize.x;\n"
      "  int i = idx % w;\n"
      "  int j = (idx - i) / texSize.x;\n"
      "  return ivec2(i, j);\n"
      "}"
#endif
  );

  vtkShaderProgram::Substitute(FSSource, "//VTK::System::Dec",
    version +
      "#ifdef GL_ES\n"
      "#ifdef GL_FRAGMENT_PRECISION_HIGH\n"
      "precision highp float;\n"
      "precision highp sampler2D;\n"
      "precision highp sampler3D;\n"
      "#else\n"
      "precision mediump float;\n"
      "precision mediump sampler2D;\n"
      "precision mediump sampler3D;\n"
      "#endif\n"
#ifdef GL_ES_VERSION_3_0
      "#define texelFetchBuffer(a,b) texelFetch(a, Get2DIndexFrom1DIndex(b, textureSize(a, 0)), "
      "0)\n"
#else
      "#define texelFetchBuffer texelFetch\n"
#endif
      "#define texture1D texture\n"
      "#define texture2D texture\n"
      "#define texture3D texture\n"
      "#else // GL_ES\n"
      "#define highp\n"
      "#define mediump\n"
      "#define lowp\n"
      "#if __VERSION__ >= 150\n"
      "#define texelFetchBuffer texelFetch\n"
      "#define texture1D texture\n"
      "#define texture2D texture\n"
      "#define texture3D texture\n"
      "#endif\n"
      "#endif // GL_ES\n"
      "#define varying in\n" // to be safe
#ifdef GL_ES_VERSION_3_0
      "ivec2 Get2DIndexFrom1DIndex(int idx, ivec2 texSize)\n"
      "{\n"
      "  int w = texSize.x;\n"
      "  int i = idx % w;\n"
      "  int j = (idx - i) / texSize.x;\n"
      "  return ivec2(i, j);\n"
      "}"
#endif
  );

  vtkShaderProgram::Substitute(GSSource, "//VTK::System::Dec",
    version +
      "#ifdef GL_ES\n"
      "#ifdef GL_FRAGMENT_PRECISION_HIGH\n"
      "precision highp float;\n"
      "#else\n"
      "precision mediump float;\n"
      "#endif\n"
      "#else // GL_ES\n"
      "#define highp\n"
      "#define mediump\n"
      "#define lowp\n"
      "#endif // GL_ES\n");

  for (std::string* tessSource : { &TCSSource, &TESSource })
  {
    std::string extensionEnable;
    if (this->OpenGLMajorVersion < 4)
    {
      extensionEnable = "#extension GL_ARB_tessellation_shader : enable\n";
    }
    vtkShaderProgram::Substitute(*tessSource, "//VTK::System::Dec",
      version + extensionEnable +
        "#if __VERSION__ >= 150\n"
        "#define texelFetchBuffer texelFetch\n"
        "#endif\n");
  }

  unsigned int count = 0;
  std::string fragDecls;
  bool done = false;
  while (!done)
  {
    std::ostringstream src;
    std::ostringstream dst;
    src << "gl_FragData[" << count << "]";
    // this naming has to match the bindings
    // in vtkOpenGLShaderProgram.cxx
    dst << "fragOutput" << count;
    done = !vtkShaderProgram::Substitute(FSSource, src.str(), dst.str());
    if (!done)
    {
#ifdef GL_ES_VERSION_3_0
      src.str("");
      src.clear();
      src << count;
      fragDecls += "layout(location = " + src.str() + ") ";
#endif
      fragDecls += "out vec4 " + dst.str() + ";\n";
      count++;
    }
  }
#ifdef GL_ES_VERSION_3_0
  // Emulate texture buffers with 2D textures.
  vtkShaderProgram::Substitute(VSSource, "samplerBuffer", "sampler2D");
  vtkShaderProgram::Substitute(FSSource, "samplerBuffer", "sampler2D");
#endif
  vtkShaderProgram::Substitute(FSSource, "//VTK::Output::Dec", fragDecls);
  return count;
}

vtkShaderProgram* vtkOpenGLShaderCache::ReadyShaderProgram(
  std::map<vtkShader::Type, vtkShader*> shaders, vtkTransformFeedback* cap)
{
  vtkShader* vertShader = nullptr;
  vtkShader* fragShader = nullptr;
  // vertex and fragment shader must always be provided.
  auto vsIter = shaders.find(vtkShader::Vertex);
  if (vsIter != shaders.end())
  {
    vertShader = vsIter->second;
  }
  else
  {
    vtkErrorMacro(<< "A vertex shader is required!");
    return nullptr;
  }
  auto fsIter = shaders.find(vtkShader::Fragment);
  if (fsIter != shaders.end())
  {
    fragShader = fsIter->second;
  }
  else
  {
    vtkErrorMacro(<< "A fragment shader is required!");
    return nullptr;
  }
  // now prepare placeholders for optional shaders.
  vtkSmartPointer<vtkShader> geomShader, tcShader, teShader;
  auto gsIter = shaders.find(vtkShader::Geometry);
  if (gsIter != shaders.end())
  {
    geomShader = gsIter->second;
  }
  else
  {
    geomShader = vtk::TakeSmartPointer(vtkShader::New());
    shaders[vtkShader::Geometry] = geomShader;
  }
  auto tcsIter = shaders.find(vtkShader::TessControl);
  if (tcsIter != shaders.end())
  {
    tcShader = tcsIter->second;
  }
  else
  {
    tcShader = vtk::TakeSmartPointer(vtkShader::New());
    shaders[vtkShader::TessControl] = tcShader;
  }
  auto tesIter = shaders.find(vtkShader::TessEvaluation);
  if (tesIter != shaders.end())
  {
    teShader = tesIter->second;
  }
  else
  {
    teShader = vtk::TakeSmartPointer(vtkShader::New());
    shaders[vtkShader::TessEvaluation] = teShader;
  }
  std::string VSSource = vertShader->GetSource();
  std::string FSSource = fragShader->GetSource();
  std::string GSSource = geomShader->GetSource();
  std::string TCSSource = tcShader->GetSource();
  std::string TESSource = teShader->GetSource();

  unsigned int count =
    this->ReplaceShaderValues(VSSource, FSSource, GSSource, TCSSource, TESSource);
  vertShader->SetSource(VSSource);
  fragShader->SetSource(FSSource);
  geomShader->SetSource(GSSource);
  tcShader->SetSource(TCSSource);
  teShader->SetSource(TESSource);

  vtkShaderProgram* shader = this->GetShaderProgram(shaders);
  shader->SetNumberOfOutputs(count);

  return this->ReadyShaderProgram(shader, cap);
}

// return nullptr if there is an issue
vtkShaderProgram* vtkOpenGLShaderCache::ReadyShaderProgram(const char* vertexCode,
  const char* fragmentCode, const char* geometryCode, vtkTransformFeedback* cap)
{
  return this->ReadyShaderProgram(vertexCode, fragmentCode, geometryCode, "", "", cap);
}

// return nullptr if there is an issue
vtkShaderProgram* vtkOpenGLShaderCache::ReadyShaderProgram(const char* vertexCode,
  const char* fragmentCode, const char* geometryCode, const char* tessControlCode,
  const char* tessEvalCode, vtkTransformFeedback* cap)
{
  // perform system wide shader replacements
  // desktops to not use precision statements
  std::string VSSource = vertexCode ? vertexCode : "";
  std::string FSSource = fragmentCode ? fragmentCode : "";
  std::string GSSource = geometryCode ? geometryCode : "";
  std::string TCSSource = tessControlCode ? tessControlCode : "";
  std::string TESSource = tessEvalCode ? tessEvalCode : "";

  unsigned int count =
    this->ReplaceShaderValues(VSSource, FSSource, GSSource, TCSSource, TESSource);
  vtkShaderProgram* shader = this->GetShaderProgram(
    VSSource.c_str(), FSSource.c_str(), GSSource.c_str(), TCSSource.c_str(), TESSource.c_str());
  shader->SetNumberOfOutputs(count);

  return this->ReadyShaderProgram(shader, cap);
}

// return nullptr if there is an issue
vtkShaderProgram* vtkOpenGLShaderCache::ReadyShaderProgram(
  vtkShaderProgram* shader, vtkTransformFeedback* cap)
{
  if (!shader)
  {
    return nullptr;
  }

  if (shader->GetTransformFeedback() != cap)
  {
    this->ReleaseCurrentShader();
    shader->ReleaseGraphicsResources(nullptr);
    shader->SetTransformFeedback(cap);
  }

  // compile if needed
  if (!shader->GetCompiled() && !shader->CompileShader())
  {
    return nullptr;
  }

  // bind if needed
  if (!this->BindShader(shader))
  {
    return nullptr;
  }

  return shader;
}

vtkShaderProgram* vtkOpenGLShaderCache::GetShaderProgram(
  std::map<vtkShader::Type, vtkShader*> shaders)
{
  // compute the MD5 and the check the map
  std::string result;
  this->Internal->ComputeMD5({ shaders[vtkShader::Vertex]->GetSource().c_str(),
                               shaders[vtkShader::Fragment]->GetSource().c_str(),
                               shaders[vtkShader::Geometry]->GetSource().c_str(),
                               shaders[vtkShader::TessControl]->GetSource().c_str(),
                               shaders[vtkShader::TessEvaluation]->GetSource().c_str() },
    result);

  // does it already exist?
  typedef std::map<std::string, vtkShaderProgram*>::const_iterator SMapIter;
  SMapIter found = this->Internal->ShaderPrograms.find(result);
  if (found == this->Internal->ShaderPrograms.end())
  {
    // create one
    vtkShaderProgram* sps = vtkShaderProgram::New();
    sps->SetVertexShader(shaders[vtkShader::Vertex]);
    sps->SetFragmentShader(shaders[vtkShader::Fragment]);
    sps->SetGeometryShader(shaders[vtkShader::Geometry]);
    sps->SetTessControlShader(shaders[vtkShader::TessControl]);
    sps->SetTessEvaluationShader(shaders[vtkShader::TessEvaluation]);
    sps->SetMD5Hash(result); // needed?
    this->Internal->ShaderPrograms.insert(std::make_pair(result, sps));
    return sps;
  }
  else
  {
    return found->second;
  }
}

vtkShaderProgram* vtkOpenGLShaderCache::GetShaderProgram(const char* vertexCode,
  const char* fragmentCode, const char* geometryCode, const char* tessControlCode,
  const char* tessEvalCode)
{
  // compute the MD5 and the check the map
  std::string result;
  this->Internal->ComputeMD5(
    { vertexCode, fragmentCode, geometryCode, tessControlCode, tessEvalCode }, result);

  // does it already exist?
  typedef std::map<std::string, vtkShaderProgram*>::const_iterator SMapIter;
  SMapIter found = this->Internal->ShaderPrograms.find(result);
  if (found == this->Internal->ShaderPrograms.end())
  {
    // create one
    vtkShaderProgram* sps = vtkShaderProgram::New();
    sps->GetVertexShader()->SetSource(vertexCode);
    sps->GetFragmentShader()->SetSource(fragmentCode);
    if (geometryCode != nullptr)
    {
      sps->GetGeometryShader()->SetSource(geometryCode);
    }
    if (tessControlCode != nullptr)
    {
      sps->GetTessControlShader()->SetSource(tessControlCode);
    }
    if (tessEvalCode != nullptr)
    {
      sps->GetTessEvaluationShader()->SetSource(tessEvalCode);
    }
    sps->SetMD5Hash(result); // needed?
    this->Internal->ShaderPrograms.insert(std::make_pair(result, sps));
    return sps;
  }
  else
  {
    return found->second;
  }
}

void vtkOpenGLShaderCache::ReleaseGraphicsResources(vtkWindow* win)
{
  // NOTE:
  // In the current implementation as of October 26th, if a shader
  // program is created by ShaderCache then it should make sure
  // that it releases the graphics resources used by these programs.
  // It is not wisely for callers to do that since then they would
  // have to loop over all the programs were in use and invoke
  // release graphics resources individually.

  this->ReleaseCurrentShader();

  typedef std::map<std::string, vtkShaderProgram*>::const_iterator SMapIter;
  SMapIter iter = this->Internal->ShaderPrograms.begin();
  for (; iter != this->Internal->ShaderPrograms.end(); ++iter)
  {
    iter->second->ReleaseGraphicsResources(win);
  }
  this->OpenGLMajorVersion = 0;
}

void vtkOpenGLShaderCache::ReleaseCurrentShader()
{
  // release prior shader
  if (this->LastShaderBound)
  {
    this->LastShaderBound->Release();
    this->LastShaderBound = nullptr;
  }
}

int vtkOpenGLShaderCache::BindShader(vtkShaderProgram* shader)
{
  if (this->LastShaderBound != shader)
  {
    // release prior shader
    if (this->LastShaderBound)
    {
      this->LastShaderBound->Release();
    }
    shader->Bind();
    this->LastShaderBound = shader;
  }

  if (shader->IsUniformUsed("vtkElapsedTime"))
  {
    shader->SetUniformf("vtkElapsedTime", this->ElapsedTime);
  }

  return 1;
}

//------------------------------------------------------------------------------
void vtkOpenGLShaderCache::PrintSelf(ostream& os, vtkIndent indent)
{
  this->Superclass::PrintSelf(os, indent);
}
VTK_ABI_NAMESPACE_END
