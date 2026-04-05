#include <SDL3/SDL.h>
#include <math.h>

#define G 1.0
#define EPSILON 0.05
#define DT 0.005
#define TRAIL 1000

typedef struct {
  double x, y;
  double vx, vy;
  double mass;
} body;

void derivatives(body *bodies, body *derivs, int n);
void rk4_step(body *b, int n, double dt);
void draw_circle(SDL_Renderer *r, float cx, float cy, float radius);

int main() {
  // figure-8
  // body bodies[3] = {
  //     {0.97000436, -0.24308753, 0.466203685, 0.43236573, 1},
  //     {-0.97000436, 0.24308753, 0.466203685, 0.43236573, 1},
  //     {0, 0, -0.93240737, -0.86473146, 1},
  // };
  // simple solar system
  // body bodies[4] = {
  //     {0, 0, 0, 0, 100},  // sun
  //     {2, 0, 0, 7.07, 1}, // planet 1
  //     {4, 0, 0, 5.0, 2},  // planet 2
  //     {6, 0, 0, 4.08, 5}  // planet 3
  // };
  // stable 4 bodies
  body bodies[4] = {{-1, -1, 0.3, -0.3, 1},
                    {1, -1, 0.3, 0.3, 1},
                    {1, 1, -0.3, 0.3, 1},
                    {-1, 1, -0.3, -0.3, 1}};
  int n = sizeof(bodies) / sizeof(body);

  // Trails
  double trail[n][TRAIL][2];
  int trail_index = 0;

  SDL_Window *window;
  SDL_Renderer *renderer;
  SDL_Init(SDL_INIT_VIDEO);
  SDL_CreateWindowAndRenderer("N-Body Simulation", 1200, 900, 0, &window,
                              &renderer);

  int running = 1;
  SDL_Event event;

  while (running) {
    while (SDL_PollEvent(&event)) {
      if (event.type == SDL_EVENT_QUIT)
        running = 0;
    }

    // Physics step (multiple substeps for stability)
    for (int i = 0; i < 3; i++)
      rk4_step(bodies, n, DT);

    // Store trails
    for (int i = 0; i < n; i++) {
      trail[i][trail_index][0] = bodies[i].x;
      trail[i][trail_index][1] = bodies[i].y;
    }
    trail_index = (trail_index + 1) % TRAIL;

    // Compute center of mass
    double cx_mass = 0, cy_mass = 0, total_mass = 0;
    for (int i = 0; i < n; i++) {
      cx_mass += bodies[i].x * bodies[i].mass;
      cy_mass += bodies[i].y * bodies[i].mass;
      total_mass += bodies[i].mass;
    }
    cx_mass /= total_mass;
    cy_mass /= total_mass;

    // Compute max distance for dynamic scaling
    double max_dist = 0;
    for (int i = 0; i < n; i++) {
      double dx = bodies[i].x - cx_mass;
      double dy = bodies[i].y - cy_mass;
      double d = sqrt(dx * dx + dy * dy);
      if (d > max_dist)
        max_dist = d;
    }

    float screen_cx = 600;
    float screen_cy = 450;
    float margin = 100;
    float scale = (900 - margin) / (2 * max_dist + 1e-5);

    SDL_SetRenderDrawColor(renderer, 0, 0, 0, 255);
    SDL_RenderClear(renderer);

    // Draw trails
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < TRAIL; j++) {
        int idx = (trail_index + j) % TRAIL;

        // dotted effect
        if (j % 3 != 0)
          continue;

        float x = screen_cx + (trail[i][idx][0] - cx_mass) * scale;
        float y = screen_cy + (trail[i][idx][1] - cy_mass) * scale;

        int alpha = (j * 255) / TRAIL;

        // optional: color per body (same logic as bodies)
        if (bodies[i].mass > 500)
          SDL_SetRenderDrawColor(renderer, 255, 200, 50, alpha);
        else if (bodies[i].mass > 20)
          SDL_SetRenderDrawColor(renderer, 255, 100, 100, alpha);
        else
          SDL_SetRenderDrawColor(renderer, 100, 150, 255, alpha);

        SDL_RenderPoint(renderer, x, y);
      }
    }

    // Draw bodies
    for (int i = 0; i < n; i++) {
      float x = screen_cx + (bodies[i].x - cx_mass) * scale;
      float y = screen_cy + (bodies[i].y - cy_mass) * scale;

      float size = 2 + sqrt(bodies[i].mass) * 2;
      if (size > 25)
        size = 25;

      // Color by mass
      if (bodies[i].mass > 500)
        SDL_SetRenderDrawColor(renderer, 255, 200, 50, 255);
      else if (bodies[i].mass > 20)
        SDL_SetRenderDrawColor(renderer, 255, 100, 100, 255);
      else
        SDL_SetRenderDrawColor(renderer, 100, 150, 255, 255);

      draw_circle(renderer, x, y, size);
    }

    SDL_RenderPresent(renderer);
    SDL_Delay(16);
  }

  SDL_Quit();
  return 0;
}

void derivatives(body *bodies, body *derivs, int n) {
  for (int i = 0; i < n; i++) {
    derivs[i].x = bodies[i].vx;
    derivs[i].y = bodies[i].vy;

    double ax = 0, ay = 0;

    for (int j = 0; j < n; j++) {
      if (i == j)
        continue;

      double dx = bodies[j].x - bodies[i].x;
      double dy = bodies[j].y - bodies[i].y;

      double r = sqrt(dx * dx + dy * dy + EPSILON * EPSILON);

      ax += G * bodies[j].mass * dx / (r * r * r);
      ay += G * bodies[j].mass * dy / (r * r * r);
    }

    derivs[i].vx = ax;
    derivs[i].vy = ay;
  }
}

void rk4_step(body *b, int n, double dt) {
  body k1[n], k2[n], k3[n], k4[n], temp[n];

  derivatives(b, k1, n);

  for (int i = 0; i < n; i++) {
    temp[i] = (body){b[i].x + 0.5 * dt * k1[i].x, b[i].y + 0.5 * dt * k1[i].y,
                     b[i].vx + 0.5 * dt * k1[i].vx,
                     b[i].vy + 0.5 * dt * k1[i].vy, b[i].mass};
  }
  derivatives(temp, k2, n);

  for (int i = 0; i < n; i++) {
    temp[i] = (body){b[i].x + 0.5 * dt * k2[i].x, b[i].y + 0.5 * dt * k2[i].y,
                     b[i].vx + 0.5 * dt * k2[i].vx,
                     b[i].vy + 0.5 * dt * k2[i].vy, b[i].mass};
  }
  derivatives(temp, k3, n);

  for (int i = 0; i < n; i++) {
    temp[i] =
        (body){b[i].x + dt * k3[i].x, b[i].y + dt * k3[i].y,
               b[i].vx + dt * k3[i].vx, b[i].vy + dt * k3[i].vy, b[i].mass};
  }
  derivatives(temp, k4, n);

  for (int i = 0; i < n; i++) {
    b[i].x += dt * (k1[i].x + 2 * k2[i].x + 2 * k3[i].x + k4[i].x) / 6.0;
    b[i].y += dt * (k1[i].y + 2 * k2[i].y + 2 * k3[i].y + k4[i].y) / 6.0;
    b[i].vx += dt * (k1[i].vx + 2 * k2[i].vx + 2 * k3[i].vx + k4[i].vx) / 6.0;
    b[i].vy += dt * (k1[i].vy + 2 * k2[i].vy + 2 * k3[i].vy + k4[i].vy) / 6.0;
  }
}

// Simple filled circle
void draw_circle(SDL_Renderer *r, float cx, float cy, float radius) {
  for (int w = -radius; w <= radius; w++) {
    for (int h = -radius; h <= radius; h++) {
      if (w * w + h * h <= radius * radius)
        SDL_RenderPoint(r, cx + w, cy + h);
    }
  }
}
